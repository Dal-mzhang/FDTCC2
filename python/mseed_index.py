"""Batch MiniSEED 2 record offsets from ObsPy's native reader into RecordRun arrays."""
from collections import defaultdict
import ctypes as ct
from functools import lru_cache
import os
import warnings

from obspy.io.mseed.headers import (
    FSDHS, HPTMODULUS, InternalMSEEDWarning, MS_ENDOFFILE, MS_NOERROR, MSRecord,
    clibmseed, off_t_type,
)

_Select = ct.CFUNCTYPE(ct.c_int, *(ct.c_char_p,) * 4)
_Store = ct.CFUNCTYPE(ct.c_int, ct.c_int, ct.c_int, ct.c_int64, ct.c_double,
                      ct.c_int, ct.c_int, ct.c_int, ct.c_int, ct.c_size_t,
                      ct.c_void_p, ct.c_void_p)
_Log = ct.CFUNCTYPE(None, ct.c_char_p)


@lru_cache(maxsize=1)
def check_abi(library):
    """Check all accessed fields before passing a raw function address to C."""
    fields = ('record', 'reclen', 'fsdh', 'network', 'station', 'location',
              'channel', 'starttime', 'samprate', 'samplecnt', 'encoding',
              'byteorder', 'datasamples', 'numsamples', 'sampletype')
    layout = [ct.sizeof(MSRecord), ct.sizeof(off_t_type),
              FSDHS.data_offset.offset, FSDHS.data_offset.size]
    for field in fields:
        member = getattr(MSRecord, field)
        layout.extend((member.offset, member.size))
    compatible = library.fdtcc_mseed_abi
    compatible.argtypes = [ct.POINTER(ct.c_size_t), ct.c_size_t]
    compatible.restype = ct.c_int
    if (HPTMODULUS != 1_000_000 or MS_ENDOFFILE != 1 or MS_NOERROR != 0 or
            not compatible((ct.c_size_t * len(layout))(*layout), len(layout))):
        raise RuntimeError('Incompatible libmseed layout. Use ObsPy 1.4.2 and rebuild FDTCC2')
    native_scan = library.fdtcc_mseed_scan
    native_scan.argtypes = [ct.c_void_p, ct.c_char_p, ct.c_uint64, ct.c_double,
                            _Select, _Store, ct.POINTER(ct.c_uint64)]
    native_scan.restype = ct.c_char_p


# ObsPy installs global callbacks for each individual libmseed call. Install
# them once for this entire scan and leave a live callback after it returns.
@_Log
def _ignore(message):
    pass


def scan(library, path, wanted, delta, RecordRun):
    """Scan one file, on the indexing thread, before parallel waveform reads."""
    check_abi(library)
    runs = defaultdict(list)
    channels = [None]  # Slot zero skips an unrequested channel.
    errors = []
    notices = []
    omitted = 0

    @_Log
    def diagnostic(message):
        nonlocal omitted
        if message.startswith(b'ERROR: ') and not errors:
            errors.append(ValueError(message[7:].decode(errors='replace').strip()))
        elif message.startswith(b'INFO: '):
            # A recurring header warning can appear once on every record.
            if len(notices) < 16:
                notices.append(message[6:].decode(errors='replace').strip())
            else:
                omitted += 1

    @_Select
    def select(net, sta, loc, cha):
        try:
            ident = tuple(code.decode('ascii').strip() for code in (net, sta, loc, cha))
            if '.'.join((ident[0], ident[1], ident[3])) not in wanted:
                return 0
            channels.append(runs[ident])
            return len(channels) - 1
        except Exception as exc:
            errors.append(exc)
            return -1

    @_Store
    def store(slot, first, start_us, rate, size, encoding, order, offset, n, positions, ends):
        try:
            parts = channels[slot]
            if first:
                parts.append(RecordRun(path, start_us * 1000, rate, size))
            run = parts[-1]
            run.encoding, run.byteorder, run.data_offset = encoding, order, offset
            run.offsets.frombytes(ct.string_at(positions, n * 8))
            run.ends.frombytes(ct.string_at(ends, n * 8))
            run.count = run.ends[-1]
            return 1
        except Exception as exc:
            errors.append(exc)
            return 0

    lib = clibmseed.lib
    position = ct.c_uint64()
    lib.setupLogging(diagnostic, _ignore)
    try:
        error = library.fdtcc_mseed_scan(lib.ms_readmsr_r, os.fsencode(path),
                                         path.stat().st_size, delta, select, store,
                                         ct.byref(position))
    finally:
        lib.setupLogging(_ignore, _ignore)
    for notice in notices:
        warnings.warn(notice, InternalMSEEDWarning)
    if omitted:
        warnings.warn(f'{omitted} further MiniSEED notices for {path}', InternalMSEEDWarning)
    if errors:
        raise errors[0]
    if error:
        raise ValueError(f'{error.decode()} in {path} at byte {position.value}')
    return runs
