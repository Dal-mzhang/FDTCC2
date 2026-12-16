"""Index input files in memory and serve bounded, gap-aware waveform windows."""
from array import array
from bisect import bisect_right
from collections import Counter, defaultdict, OrderedDict
import ctypes as ct
from dataclasses import dataclass
import math
import os
from pathlib import Path
import threading

import numpy as np
from obspy import UTCDateTime
from obspy.io.mseed.core import _is_mseed
from obspy.io.mseed.headers import (clibmseed, HPTMODULUS, MS_ENDOFFILE,
                                    MS_NOERROR, MSFileParam, MSRecord)
from obspy.io.sac import SACTrace
from obspy.io.sac.core import _is_sac

CACHE_BYTES = 8 * 1024 * 1024
CHECK_SAMPLES = 65536
SAC_HEADER_BYTES = 632


def check_samples(data, path):
    if not np.isfinite(data).all():
        raise ValueError(f'Nonfinite or float32-overflow samples in {path}')


def check_rate(rate, delta, path):
    if not math.isfinite(rate) or rate <= 0 or abs(1 / rate - delta) > 1e-5 * delta:
        raise ValueError(f'Incompatible sample interval for {path}. Resample explicitly before FDTCC')


def sac_id(header, path):
    codes = [header.knetwk, header.kstnm, header.kcmpnm]
    if not all(codes):
        stem = path.stem if path.suffix.lower() == '.sac' else path.name
        fallback = stem.split('.')
        if len(fallback) != 3 or not all(fallback):
            raise ValueError(f'Missing SAC identifiers in {path}. Supply headers or use NET.STA.CHA')
        if any(code and code != field for code, field in zip(codes, fallback)):
            raise ValueError(f'SAC identifiers conflict with {path.name}')
        codes = fallback
    net, sta, channel = codes
    return net, sta, header.khole or '', channel


def sac_start(header, reference, event_cut, shared):
    """Keep relative B-O for event cuts and recover legacy midnight-relative data."""
    if header.b is None or not math.isfinite(header.b):
        raise ValueError('SAC requires a finite B')
    origin = header.o
    if origin is not None and not math.isfinite(origin):
        raise ValueError('Invalid SAC origin marker O')
    if event_cut and not shared and origin is not None:
        return reference.ns + round((header.b - origin) * 1e9), 'event_relative'
    fields = (header.nzyear, header.nzjday, header.nzhour, header.nzmin,
              header.nzsec, header.nzmsec)
    if all(field is None for field in fields) and origin is not None:
        midnight = UTCDateTime(reference.date)
        return midnight.ns + round((header.b - origin) * 1e9), 'midnight_relative'
    if any(field is None for field in fields):
        raise ValueError('Incomplete SAC reference clock. Supply UTC or legacy B and O')
    return header.reftime.ns + round(header.b * 1e9), 'utc'


@dataclass
class SacFile:
    path: Path
    start_ns: int
    rate: float
    count: int
    dtype: str

    def samples(self, first, count, cache):
        with self.path.open('rb') as source:
            source.seek(SAC_HEADER_BYTES + 4 * first)
            data = np.fromfile(source, dtype=self.dtype, count=count)
        if len(data) != count:
            raise ValueError(f'Truncated SAC data in {self.path}')
        return data.astype(np.float32, copy=False)


def sac_file(path, header, start_ns, delta):
    if header.iftype != 'itime' or not header.leven or not header.npts or header.npts < 0:
        raise ValueError(f'Expected nonempty, evenly sampled SAC time series in {path}')
    if not header.delta or header.delta <= 0:
        raise ValueError(f'Invalid SAC DELTA in {path}')
    # Avoid accumulating a float32 rounding error over a full day.
    rate = 1 / (delta if header.delta == np.float32(delta) else header.delta)
    check_rate(rate, delta, path)
    dtype = '<f4' if header.byteorder == 'little' else '>f4'
    # Preserve archive-wide rejection of NaN/Inf without retaining whole traces.
    with path.open('rb') as source:
        source.seek(SAC_HEADER_BYTES)
        for start in range(0, header.npts, CHECK_SAMPLES):
            data = np.fromfile(source, dtype=dtype, count=min(CHECK_SAMPLES, header.npts - start))
            check_samples(data, path)
    return SacFile(path, start_ns, rate, header.npts, dtype)


class RecordCache:
    """Byte- and count-limited LRU of decoded MiniSEED records."""

    def __init__(self, limit=CACHE_BYTES):
        self.limit = limit
        self.records = OrderedDict()
        self.size = self.peak = self.decodes = self.hits = 0
        # ObsPy 1.4 installs process-wide libmseed logging callbacks.
        self.lock = threading.Lock()

    def get(self, path, offset, size, count):
        key = (path, offset)
        with self.lock:
            if key in self.records:
                self.hits += 1
                self.records.move_to_end(key)
                return self.records[key]
            data = decode_record(path, offset, size, count)
            self.decodes += 1
            while self.records and (self.size + data.nbytes > self.limit or len(self.records) >= 2048):
                self.size -= self.records.popitem(last=False)[1].nbytes
            if data.nbytes <= self.limit:
                self.records[key] = data
                self.size += data.nbytes
                self.peak = max(self.peak, self.size)
            return data


def decode_record(path, offset, size, count):
    with path.open('rb') as source:
        source.seek(offset)
        payload = np.fromfile(source, dtype=np.int8, count=size)
    if len(payload) != size:
        raise ValueError(f'Truncated MiniSEED record in {path} at {offset}')
    record = ct.POINTER(MSRecord)()
    try:
        status = clibmseed.msr_parse(payload, size, ct.byref(record), size, 1, 0)
        if status != MS_NOERROR or not record or record.contents.numsamples != count:
            raise ValueError(f'Cannot decode MiniSEED record in {path} at {offset}')
        rec = record.contents
        sample_type = {b'i': ct.c_int32, b'f': ct.c_float, b'd': ct.c_double}.get(rec.sampletype)
        if not sample_type or not rec.datasamples:
            raise ValueError(f'Unsupported MiniSEED sample type in {path}')
        values = np.ctypeslib.as_array((sample_type * count).from_address(rec.datasamples))
        # libmseed releases the underlying array in msr_free.
        data = values.astype(np.float32, copy=True)
        check_samples(data, path)
        return data
    finally:
        clibmseed.msr_free(ct.byref(record))


class RecordRun:
    """One continuous channel run. Keep byte positions and sample ends, no payloads."""

    def __init__(self, path, start_ns, rate, size):
        self.path = path
        self.start_ns = start_ns
        self.rate = rate
        self.size = size
        self.offsets = array('Q')
        self.ends = array('Q')
        self.count = 0

    def continues(self, start_ns, rate, size):
        distance = (start_ns - self.start_ns) * self.rate / 1e9
        return self.size == size and self.rate == rate and abs(distance - self.count) <= .01

    def append(self, position, npts):
        self.count += npts
        self.offsets.append(position)
        self.ends.append(self.count)

    def samples(self, first, count, cache):
        result = np.empty(count, dtype=np.float32)
        i = bisect_right(self.ends, first)
        stop = first + count
        while first < stop:
            start = self.ends[i - 1] if i else 0
            end = self.ends[i]
            data = cache.get(self.path, self.offsets[i], self.size, end - start)
            length = min(end, stop) - first
            pos = count - (stop - first)
            result[pos:pos + length] = data[first - start:first - start + length]
            first += length
            i += 1
        return result


def check_float_record(rec, path):
    # FLOAT32/64 payloads can be checked directly. Integer and STEIM samples
    # are finite by construction and need no decompression during indexing.
    width = 4 if rec.encoding == 4 else 8
    offset = rec.fsdh.contents.data_offset
    if offset + width * rec.samplecnt > rec.reclen:
        raise ValueError(f'Truncated floating point record in {path}')
    dtype = ('>' if rec.byteorder else '<') + f'f{width}'
    data = np.frombuffer(ct.string_at(rec.record, rec.reclen), dtype=dtype,
                         count=rec.samplecnt, offset=offset)
    if width == 8:
        with np.errstate(over='ignore', invalid='ignore'):
            data = data.astype(np.float32)
    check_samples(data, path)


def mseed_runs(path, wanted, delta):
    """Use ObsPy's bundled libmseed reader in header-only mode, one record at a time."""
    handle = ct.POINTER(MSFileParam)()
    record = ct.POINTER(MSRecord)()
    position = ct.c_longlong()
    expected = 0
    runs = defaultdict(list)
    filename = os.fsencode(path)
    read_record = clibmseed.ms_readmsr_r
    previous = None
    selected = False
    try:
        while True:
            status = read_record(ct.byref(handle), ct.byref(record), filename,
                                 -1, ct.byref(position), None, 0, 0, 0)
            if status == MS_ENDOFFILE:
                break
            if status != MS_NOERROR or position.value != expected:
                raise ValueError(f'Invalid MiniSEED record at byte {expected}')
            rec = record.contents
            expected += rec.reclen
            if not rec.samplecnt:
                continue
            raw_id = rec.network, rec.station, rec.location, rec.channel
            if raw_id != previous:
                previous = raw_id
                ident = tuple(field.decode('ascii').strip() for field in raw_id)
                selected = channel_name(ident) in wanted
            if not selected:
                continue
            check_rate(rec.samprate, delta, path)
            if rec.encoding in (4, 5):
                check_float_record(rec, path)
            start = rec.starttime * (10**9 // HPTMODULUS)
            parts = runs[ident]
            if not parts or not parts[-1].continues(start, rec.samprate, rec.reclen):
                parts.append(RecordRun(path, start, rec.samprate, rec.reclen))
            parts[-1].append(position.value, rec.samplecnt)
    finally:
        read_record(ct.byref(handle), ct.byref(record), None, -1, None, None, 0, 0, 0)
    if expected != path.stat().st_size:
        raise ValueError(f'Incomplete MiniSEED record in {path} at byte {expected}')
    return runs


def channel_name(ident):
    net, sta, _, channel = ident
    return f'{net}.{sta}.{channel}'


class Channel:
    def __init__(self, name, parts, cache):
        parts.sort(key=lambda part: part.start_ns)
        self.start_ns = parts[0].start_ns
        self.rate = parts[0].rate
        self.starts = []
        self.spans = []
        for part in parts:
            raw = (part.start_ns - self.start_ns) * self.rate / 1e9
            offset = round(raw)
            if part.rate != self.rate or abs(raw - offset) > .01:
                raise ValueError(f'Conflicting sample rates or timing in {name}')
            # Sorted starts guarantee any overlap with a new part is covered
            # continuously up to the current end, even for nested duplicates.
            end = self.spans[-1][0] if self.spans else 0
            overlap = min(max(0, end - offset), part.count)
            for i in range(0, overlap, CHECK_SAMPLES):
                n = min(CHECK_SAMPLES, overlap - i)
                existing, _ = self.window(offset + i, n, cache)
                if not np.array_equal(existing, part.samples(i, n, cache)):
                    raise ValueError(f'Conflicting overlapping samples in {name}')
            if overlap < part.count:
                self.starts.append(offset + overlap)
                self.spans.append((offset + part.count, offset, part))

    def window(self, first, count, cache):
        stop = first + count
        if first < 0 or count < 1 or stop > self.spans[-1][0]:
            return None, 'outside_coverage'
        i = bisect_right(self.starts, first) - 1
        end, origin, part = self.spans[i]
        if stop <= end:
            return part.samples(first - origin, count, cache), None
        result = np.empty(count, dtype=np.float32)
        cursor = first
        while cursor < stop:
            end, origin, part = self.spans[i]
            if self.starts[i] > cursor or cursor >= end:
                return None, 'gap'
            right = min(stop, end)
            result[cursor - first:right - first] = part.samples(cursor - origin, right - cursor, cache)
            cursor = right
            i += 1
        return result, None


class Waveforms:
    def __init__(self, waves, folders, wanted, mode, delta):
        self.cache = RecordCache()
        self.missing = Counter()
        self.windows = 0
        self.stats_lock = threading.Lock()
        self.formats = {}
        self.clocks = Counter()
        self.folders = {}
        self.records = 0
        self.index_bytes = 0
        # Group by physical file across both directory links and individual links.
        sources = defaultdict(list)
        for folder, time in folders.items():
            reference = UTCDateTime(time)
            self.folders[folder] = (reference.ns, {})
            directory = waves / folder
            if not directory.is_dir():
                continue
            for path in sorted(directory.iterdir()):
                if (not path.is_file() or path.name.startswith('.') or
                        path.suffix.lower() in ('.txt', '.xml', '.json', '.log')):
                    continue
                info = path.stat()
                sources[info.st_dev, info.st_ino].append((folder, path, reference))

        groups = defaultdict(list)
        owners = {}
        for aliases in sources.values():
            path = aliases[0][1].resolve()
            shared = len({folder for folder, _, _ in aliases}) > 1
            try:
                if _is_mseed(str(path)):
                    fmt = 'MSEED'
                    runs = mseed_runs(path, wanted, delta)
                    for parts in runs.values():
                        for part in parts:
                            self.records += len(part.ends)
                            self.index_bytes += len(part.ends) * 16
                elif _is_sac(str(path)):
                    fmt = 'SAC'
                    header = SACTrace.read(str(path), headonly=True, checksize=True)
                    ident = sac_id(header, aliases[0][1])
                    if channel_name(ident) not in wanted:
                        continue
                    start, clock = sac_start(header, aliases[0][2], mode == 1, shared)
                    self.clocks[clock] += 1
                    runs = {ident: [sac_file(path, header, start, delta)]}
                else:
                    raise ValueError('Expected binary SAC or MiniSEED 2')
            except Exception as exc:
                raise ValueError(f'Cannot read {path}: {exc}') from exc
            for ident, parts in runs.items():
                self.formats[str(path)] = fmt
                name = channel_name(ident)
                for folder in {alias[0] for alias in aliases}:
                    key = (folder, name)
                    previous_id, previous_fmt = owners.setdefault(key, (ident, fmt))
                    if previous_id != ident:
                        raise ValueError(f'Ambiguous location codes for {folder}/{name}')
                    if previous_fmt != fmt:
                        raise ValueError(f'Both SAC and MiniSEED supply {folder}/{name}. Select one format per channel')
                    groups[key].extend(parts)
        if not self.formats:
            raise ValueError('No matching MiniSEED or SAC channels were found')
        for (folder, name), parts in groups.items():
            self.folders[folder][1][name] = Channel(name, parts, self.cache)

    def cut(self, name, begin, end):
        _, folder, name = name.rsplit('/', 2)
        reference, channels = self.folders[folder]
        channel = channels.get(name)
        reason = 'missing_channel'
        if channel is not None:
            first = round((begin - (channel.start_ns - reference) / 1e9) * channel.rate)
            count = round((end - begin) * channel.rate)
            data, reason = channel.window(first, count, self.cache)
        with self.stats_lock:
            if reason:
                self.missing[reason] += 1
                return None
            self.windows += 1
        return data, 1 / channel.rate
