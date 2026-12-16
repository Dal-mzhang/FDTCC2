
"""One transfer of the validated channel map, with borrowed MiniSEED index arrays."""
from contextlib import contextmanager, ExitStack
import ctypes as ct
import os
import resource
import sys


class Span(ct.Structure):
    _fields_ = [
        ('path', ct.c_char_p),
        ('first', ct.c_int64), ('end', ct.c_int64), ('origin', ct.c_int64),
        ('offsets', ct.c_void_p), ('ends', ct.c_void_p), ('records', ct.c_size_t),
        ('fd', ct.c_int), ('size', ct.c_int), ('swap', ct.c_int),
        ('encoding', ct.c_int), ('data_offset', ct.c_int),
    ]


class Channel(ct.Structure):
    _fields_ = [('name', ct.c_char * 64), ('start', ct.c_double), ('rate', ct.c_double),
                ('first', ct.c_size_t), ('count', ct.c_size_t)]


class Statistics(ct.Structure):
    _fields_ = [(k, ct.c_uint64) for k in
                ('reads', 'missing', 'outside', 'gap', 'decodes', 'hits', 'peak')]
    _fields_.append(('error', ct.c_char * 512))


@contextmanager
def native_windows(library, store):
    """Pin the borrowed arrays and hold a bounded number of read-only files open."""
    count = sum(len(channels) for _, channels in store.folders.values())
    nspans = sum(len(ch.spans) for _, channels in store.folders.values()
                 for ch in channels.values())
    slots = (Channel * count)()
    spans = (Span * nspans)()
    stats = Statistics()
    files = {}
    # Leave room for the controls, outputs and simultaneous transient opens.
    soft_limit = resource.getrlimit(resource.RLIMIT_NOFILE)[0]
    keep_open = 32 if soft_limit == resource.RLIM_INFINITY else min(32, max(0, soft_limit - 32))
    big = sys.byteorder == 'big'
    start = 0
    index = 0
    with ExitStack() as stack:
        # Sort the full lookup keys, including the slash after a variable-length ID.
        for folder in sorted(store.folders, key=lambda f: f + '/'):
            reference, channels = store.folders[folder]
            for name in sorted(channels):
                ch = channels[name]
                key = f'waves/{folder}/{name}'.encode('ascii')
                if len(key) >= 64:
                    raise ValueError('Channel name exceeds kernel path capacity')
                slots[index] = Channel(key, (ch.start_ns - reference) / 1e9,
                                       ch.rate, start, len(ch.spans))
                index += 1
                for left, (end, origin, part) in zip(ch.starts, ch.spans):
                    path = part.path
                    if path not in files and len(files) < keep_open:
                        files[path] = stack.enter_context(path.open('rb', buffering=0)).fileno()
                    span = spans[start]
                    start += 1
                    span.path = os.fsencode(path)
                    span.fd = files.get(path, -1)
                    span.first, span.end, span.origin = left, end, origin
                    if hasattr(part, 'ends'):
                        # The RecordRun objects in store retain both arrays, which
                        # must not be resized until fdtcc_end_windows returns.
                        span.offsets = part.offsets.buffer_info()[0]
                        span.ends = part.ends.buffer_info()[0]
                        span.records = len(part.ends)
                        span.size = part.size
                        span.swap = big != bool(part.byteorder)
                        span.encoding = part.encoding
                        span.data_offset = part.data_offset
                    else:
                        span.swap = big != part.dtype.startswith('>')

        decoder = (None, None, None)
        if store.records:
            from obspy.io.mseed.headers import clibmseed
            decoder = (clibmseed.lib.msr_parse, clibmseed.lib.msr_free, clibmseed.lib.setupLogging)
        begin = library.fdtcc_begin_windows
        begin.argtypes = [ct.POINTER(Channel), ct.c_size_t, ct.POINTER(Span), ct.POINTER(Statistics),
                          ct.c_size_t, ct.c_void_p, ct.c_void_p, ct.c_void_p,
                          ct.c_size_t, ct.c_size_t, ct.c_size_t]
        begin.restype = ct.c_int
        finish = library.fdtcc_end_windows
        finish.argtypes = []
        finish.restype = None
        # Release any records used to validate overlapping spans before
        # allocating the native cache. Both use the same overall payload limit.
        store.cache.records.clear()
        store.cache.size = 0
        if begin(slots, count, spans, ct.byref(stats), store.cache.limit, *decoder,
                 ct.sizeof(Channel), ct.sizeof(Span), ct.sizeof(Statistics)):
            raise RuntimeError('Incompatible native window interface. Rebuild with make -B -C src')
        try:
            yield
        finally:
            finish()
        if stats.error:
            raise ValueError(stats.error.decode(errors='replace'))
        store.windows = stats.reads
        for reason, value in [('missing_channel', stats.missing), ('outside_coverage', stats.outside),
                              ('gap', stats.gap)]:
            if value:
                store.missing[reason] += value
        store.cache.decodes += stats.decodes
        store.cache.hits += stats.hits
        store.cache.peak = max(store.cache.peak, stats.peak)
