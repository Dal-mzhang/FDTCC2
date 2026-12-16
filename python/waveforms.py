"""Index input files in memory and serve bounded, gap-aware waveform windows."""
from array import array
from bisect import bisect_right
from collections import Counter, defaultdict, OrderedDict
import ctypes as ct
from dataclasses import dataclass
from datetime import date, datetime, timedelta
import math
import os
import struct
from pathlib import Path
import sys
import threading

CACHE_BYTES = 8 * 1024 * 1024
CHECK_SAMPLES = 65536
SAC_HEADER_BYTES = 632


def check_samples(data, path):
    import numpy as np
    if not np.isfinite(data).all():
        raise ValueError(f'Nonfinite or float32-overflow samples in {path}')


def check_rate(rate, delta, path):
    if not math.isfinite(rate) or rate <= 0 or abs(1 / rate - delta) > 1e-5 * delta:
        raise ValueError(f'Incompatible sample interval for {path}. Resample explicitly before FDTCC')


class SacHeader:
    """Read just the time-series fields of the fixed, 632-byte SAC header."""
    def __init__(self, raw, endian):
        # SAC starts with 70 floating-point words, 40 integers and 24
        # eight-byte text slots. O and B are signed offsets in seconds.
        values = struct.unpack_from(endian + '8f', raw)
        ints = struct.unpack_from(endian + '40i', raw, 280)
        self.delta = values[0]
        self.b = None if values[5] == -12345 else values[5]
        self.o = None if values[7] == -12345 else values[7]
        self.clock = ints[:6]
        self.npts = ints[9]
        self.dtype = endian + 'f4'
        if ints[15] != 1 or ints[35] != 1 or self.npts <= 0:
            raise ValueError('Expected a nonempty, evenly sampled SAC time series')
        if any(x not in (-12345, 0, 1) for x in ints[36:39]):
            raise ValueError('Invalid SAC logical field')
        if not math.isfinite(self.delta) or self.delta <= 0:
            raise ValueError('Invalid SAC DELTA')

        def code(index):
            start = 440 + 8 * index
            val = raw[start:start + 8].split(b'\0', 1)[0].strip()
            return None if val in (b'', b'-12345') else val.decode('ascii')

        self.kstnm, self.khole = code(0), code(3)
        self.kcmpnm, self.knetwk = code(20), code(21)

    @classmethod
    def probe(cls, source):
        raw = source.read(SAC_HEADER_BYTES)
        if len(raw) == SAC_HEADER_BYTES:
            # In MiniSEED the bytes at the SAC version offset can be
            # arbitrary integer samples. Check its sequence field first.
            sequence = raw[:6].replace(b'\x00', b' ').strip()
            if raw[6] in b'DRQMVTSA ' and (not sequence or sequence.isdigit()):
                return None
            for endian in ('<', '>'):
                version = struct.unpack_from(endian + 'i', raw, 304)[0]
                if 1 <= version <= 20:
                    header = cls(raw, endian)
                    if os.fstat(source.fileno()).st_size != SAC_HEADER_BYTES + 4 * header.npts:
                        raise ValueError('Unexpected SAC file size')
                    return header
        return None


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
        return reference + round((header.b - origin) * 1e9), 'event_relative'
    if all(field == -12345 for field in header.clock) and origin is not None:
        midnight = reference - reference % 86_400_000_000_000
        return midnight + round((header.b - origin) * 1e9), 'midnight_relative'
    if -12345 in header.clock:
        raise ValueError('Incomplete SAC reference clock. Supply UTC or legacy B and O')
    year, doy, hour, minute, second, millis = header.clock
    if 0 <= year <= 99:
        year += 1900
    day = date(year, 1, 1) + timedelta(days=doy - 1)
    if day.year != year:
        raise ValueError('Invalid SAC Julian day')
    stamp = datetime(year, day.month, day.day, hour, minute, second, millis * 1000)
    elapsed = stamp - datetime(1970, 1, 1)
    base_ns = (elapsed.days * 86400 + elapsed.seconds) * 10**9 + millis * 10**6
    return base_ns + round(header.b * 1e9), 'utc'


@dataclass
class SacFile:
    path: Path
    start_ns: int
    rate: float
    count: int
    dtype: str

    def samples(self, first, count, cache):
        import numpy as np
        with self.path.open('rb') as source:
            source.seek(SAC_HEADER_BYTES + 4 * first)
            data = np.fromfile(source, dtype=self.dtype, count=count)
        if len(data) != count:
            raise ValueError(f'Truncated SAC data in {self.path}')
        return data.astype(np.float32, copy=False)


def sac_file(path, source, header, start_ns, delta, library):
    # Avoid accumulating a float32 rounding error over a full day.
    rate = 1 / (delta if header.delta == ct.c_float(delta).value else header.delta)
    check_rate(rate, delta, path)
    check = library.fdtcc_check_sac
    check.argtypes = [ct.c_int, ct.c_size_t, ct.c_int]
    check.restype = ct.c_int
    swap = (sys.byteorder == 'big') != header.dtype.startswith('>')
    status = check(source.fileno(), header.npts, swap)
    if status != 1:
        raise ValueError('Nonfinite SAC samples' if status == 0 else 'Truncated SAC data')
    return SacFile(path, start_ns, rate, header.npts, header.dtype)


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
    import numpy as np
    from obspy.io.mseed.headers import clibmseed, MS_NOERROR, MSRecord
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
        self.encoding, self.byteorder, self.data_offset = -1, 0, 0
        self.offsets = array('Q')
        self.ends = array('Q')
        self.count = 0

    def samples(self, first, count, cache):
        import numpy as np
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


def mseed_runs(path, wanted, delta, library=None):
    """Build the compact, per-channel sample and offset index in native code."""
    from mseed_index import scan
    if library is None:
        suffix = 'dylib' if sys.platform == 'darwin' else 'so'
        library = ct.CDLL(str(Path(__file__).resolve().parents[1] / f'bin/libfdtcc.{suffix}'))
    return scan(library, path, wanted, delta, RecordRun)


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
                import numpy as np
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
        import numpy as np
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
    def __init__(self, waves, folders, wanted, mode, delta, library=None):
        if library is None:
            suffix = 'dylib' if sys.platform == 'darwin' else 'so'
            library = ct.CDLL(str(Path(__file__).resolve().parents[1] / f'bin/libfdtcc.{suffix}'))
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
            if isinstance(time, int):
                reference = time
            else:
                from obspy import UTCDateTime
                reference = UTCDateTime(time).ns
            self.folders[folder] = (reference, {})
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
                with path.open('rb', buffering=0) as source:
                    header = SacHeader.probe(source)
                    if header is not None:
                        fmt = 'SAC'
                        ident = sac_id(header, aliases[0][1])
                        if channel_name(ident) not in wanted:
                            continue
                        start, clock = sac_start(header, aliases[0][2], mode == 1, shared)
                        self.clocks[clock] += 1
                        runs = {ident: [sac_file(path, source, header, start, delta, library)]}
                if header is None:
                    from obspy.io.mseed.core import _is_mseed
                    if not _is_mseed(str(path)):
                        raise ValueError('Expected binary SAC or MiniSEED 2')
                    fmt = 'MSEED'
                    runs = mseed_runs(path, wanted, delta, library)
                    for parts in runs.values():
                        for part in parts:
                            self.records += len(part.ends)
                            self.index_bytes += len(part.ends) * 16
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
