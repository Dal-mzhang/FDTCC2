"""Exact sample comparisons through the native index, decoder and window cache."""
import ctypes as ct
from itertools import product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from obspy import Trace, UTCDateTime


ROOT = Path(__file__).resolve().parents[1]
TYPES = {1: 'i2', 3: 'i4', 4: 'f4', 5: 'f8', 10: 'i4', 11: 'i4'}


class WaveHeader(ct.Structure):
    _fields_ = [('delta', ct.c_float), ('npts', ct.c_int)]


def native_record_reads():
    sys.path.insert(0, str(ROOT/'python'))
    try:
        from native_windows import native_windows
        from waveforms import Waveforms
        with TemporaryDirectory(prefix='fdtcc-native-') as tmp:
            return _exercise(Path(tmp), Waveforms, native_windows)
    finally:
        sys.path.pop(0)


def _exercise(root, Waveforms, native_windows):
    suffix = 'dylib' if sys.platform == 'darwin' else 'so'
    lib = ct.CDLL(str(ROOT/f'bin/libfdtcc.{suffix}'))
    read = lib.native_window
    read.argtypes = [ct.c_char_p, ct.POINTER(WaveHeader), ct.c_double, ct.c_double]
    read.restype = ct.POINTER(ct.c_float)
    free = ct.CDLL(None).free
    free.argtypes = [ct.c_void_p]
    free.restype = None

    date = '20190704'
    epoch = UTCDateTime('2019-07-04')
    folder = root/date
    folder.mkdir()
    path = folder/'PB.ST.EHZ'
    key = b'waves/20190704/PB.ST.EHZ'
    header = dict(network='PB', station='ST', channel='EHZ', sampling_rate=100)
    rng = np.random.default_rng(6)
    checked = 0

    def index():
        return Waveforms(root, {date: str(epoch)}, {'PB.ST.EHZ'}, 0, .01, lib)

    def compare(data, first, stop):
        nonlocal checked
        info = WaveHeader()
        samples = read(key, ct.byref(info), first / 100, stop / 100)
        assert samples, (first, stop)
        try:
            assert info.npts == stop - first and info.delta == np.float32(.01)
            values = np.ctypeslib.as_array(samples, shape=(info.npts,))
            np.testing.assert_array_equal(values, data[first:stop])
            checked += 1
        finally:
            free(samples)

    # Change encoding or byte order after the scanner has emitted a batch of
    # 256 records. The whole continuous run must then use libmseed to decode.
    pairs = [(i, i) for i in TYPES] + [(4, 5), (3, 10), (11, 1), (1, 4), (5, 4)]
    n = 60013
    for (a, b), left, right in product(pairs, '<>', '<>'):
        blocks = []
        with path.open('wb') as dest:
            for i, (code, endian) in enumerate(((a, left), (b, right))):
                block = rng.uniform(-30000, 30000, n).astype(TYPES[code])
                trace = Trace(block, {**header, 'starttime': epoch + i * n / 100})
                trace.write(dest, format='MSEED', encoding=code, byteorder=endian, reclen=512)
                blocks.append(block.astype('f4'))
        data = np.concatenate(blocks)
        store = index()
        spans = store.folders[date][1]['PB.ST.EHZ'].spans
        assert len(spans) == 1 and store.records > 256
        assert spans[0][2].encoding == (a if a == b and left == right else -1)
        with native_windows(lib, store):
            for first, stop in [(0, 600), (n-345, n+1), (n, n+1301), (2*n-578, 2*n)]:
                compare(data, first, stop)

    # A MiniSEED sample at byte 304 can look like a valid SAC version.
    for order in '<>':
        data = np.full(1024, 6, dtype=np.int32)
        trace = Trace(data, {**header, 'starttime': epoch})
        trace.write(str(path), format='MSEED', encoding=3, byteorder=order, reclen=512)
        with native_windows(lib, index()):
            compare(data, 0, len(data))

    # A 512-byte cache can hold only one full FLOAT32 record of this file.
    data = rng.normal(size=4000).astype('f4')
    trace = Trace(data, {**header, 'starttime': epoch})
    trace.write(str(path), format='MSEED', encoding=4, reclen=512)
    store = index()
    store.cache.limit = 512
    with native_windows(lib, store):
        for first in (0, 32, 2000, 0):
            compare(data, first, first + 8)
    assert store.cache.hits == 1 and store.cache.decodes == 3
    assert 0 < store.cache.peak <= store.cache.limit

    for fmt, order in [('MSEED', '>'), ('SAC', '>'), ('SAC', '<')]:
        trace.write(str(path), format=fmt, byteorder=order)
        store = index()
        with native_windows(lib, store):
            compare(data, 0, len(data))
        # The index promised coverage. A subsequent short read must fail the
        # job instead of silently counting a missing window or returning zeros.
        try:
            with native_windows(lib, store):
                with path.open('r+b') as source:
                    source.truncate(640)
                assert not read(key, ct.byref(WaveHeader()), 39., 40.)
        except ValueError as exc:
            assert 'Cannot read or decode' in str(exc), exc
        else:
            raise AssertionError(f'Short {fmt} read did not fail')
    return dict(sample_windows=checked, short_reads_rejected=3)


if __name__ == '__main__':
    print(native_record_reads())
