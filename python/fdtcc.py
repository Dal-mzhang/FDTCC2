"""SAC and MiniSEED input, validation, and in-memory FDTCC kernel interface."""
import ctypes as ct
import fcntl
import json
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile


ROOT=Path(__file__).resolve().parents[1]
NUMBER=re.compile(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?')

USAGE='FDTCC -F0|1 -B... -C... -W... -D... -G... station.dat ttdb.txt waveforms [enabled -C input paths]'

def numbers(text,count,label):
    fields=text.split('/')
    if len(fields)!=count:raise ValueError(f'{label} requires {count} slash-separated numbers')
    if not all(NUMBER.fullmatch(x) for x in fields):raise ValueError(f'Invalid numeric value in {label}')
    try:values=[float(x) for x in fields]
    except ValueError:raise ValueError(f'Invalid numeric value in {label}')
    if not all(math.isfinite(x) for x in values):raise ValueError(f'{label} values must be finite')
    return values

def parse(args):
    if len(args)<9:raise ValueError(USAGE)
    flags={x[:2]:x[2:] for x in args[:6]}
    if len(flags)!=6 or set(flags)!={'-F','-B','-C','-W','-D','-G'}:raise ValueError('Supply exactly the six FDTCC flags')
    if flags['-F'] not in ['0','1']:raise ValueError('-F must be 0 or 1')
    switches=flags['-C'].split('/')
    if len(switches)!=3 or any(x not in ['0','1'] for x in switches):raise ValueError('-C requires three 0/1 switches')
    if len(args)!=9+sum(x=='1' for x in switches):raise ValueError('Wrong number of paths for the -C switches')
    window=numbers(flags['-W'],6,'-W');delta,cc,snr,shift=numbers(flags['-D'],4,'-D')
    low,high=numbers(flags['-B'],2,'-B');grid=numbers(flags['-G'],4,'-G')
    if delta<=0 or not 0<=cc<=1 or shift<0:raise ValueError('-D requires delta > 0, correlation in [0,1], and maximum time difference >= 0')
    if min(window)<0 or window[0]+window[1]<=0 or window[3]+window[4]<=0:raise ValueError('-W requires nonnegative, nonempty phase windows')
    if (max(window[0]+window[1],window[3]+window[4])+2)/delta>10000000:raise ValueError('Analysis window exceeds 10 million samples')
    if (low,high)!=(-1.,-1.) and not 0<low<high<.5/delta:raise ValueError('-B must be -1/-1 or 0 < low < high < Nyquist')
    if grid[0]<=0 or grid[1]<0 or min(grid[2:])<=0:raise ValueError('-G ranges and spacings must be positive (depth range may be zero)')
    paths=[Path(x).resolve() for x in args[6:9]]
    explicit=iter(args[9:])
    paths += [Path(next(explicit) if x=='1' else name).resolve()
              for x,name in zip(switches,['event.sel','dt.ct','phase.dat'])]
    for i,path in enumerate(paths):
        if not (path.is_dir() if i==2 else path.is_file()):raise ValueError(f'Input not found: {path}')
    normalized=[f'-F{flags["-F"]}',f'-B{flags["-B"]}','-C1/1/1',f'-W{flags["-W"]}',f'-D{flags["-D"]}',f'-G{flags["-G"]}']
    return dict(flags=normalized,mode=int(flags['-F']),delta=delta,window=window,paths=list(map(str,paths)))

def lines(path):
    with Path(path).open() as source:
        for number, row in enumerate(source, 1):
            if row.strip():
                yield number, row.split()

def finite(fields,label):
    if not all(NUMBER.fullmatch(x) for x in fields):raise ValueError(f'Invalid numeric value in {label}')
    try:values=[float(x) for x in fields]
    except ValueError:raise ValueError(f'Invalid number in {label}')
    if not all(math.isfinite(x) for x in values):raise ValueError(f'Nonfinite value in {label}')
    return values

def event_id(value):
    if not re.fullmatch(r'[0-9]+',value) or not 1<=int(value)<=2147483647:raise ValueError(f'Invalid positive 32-bit event ID: {value}')
    return int(value)

def validate(job):
    from obspy import UTCDateTime
    station,table,waves,catalog,pairs,phases=map(Path,job['paths'])
    wanted=set();stations=set()
    for line,f in lines(station):
        if len(' '.join(f))>=98:raise ValueError(f'Station record too long at line {line}')
        if len(f)!=6:raise ValueError(f'Invalid station record at line {line}')
        lon,lat=finite(f[:2],'station coordinates');finite([f[5]],'station elevation')
        net,sta,channel=f[2:5]
        if not -180<=lon<=180 or not -90<=lat<=90:raise ValueError('Station coordinates outside valid range')
        if not re.fullmatch(r'[A-Za-z0-9_]{1,4}',net) or not re.fullmatch(r'[A-Za-z0-9_]{1,7}',sta) or not re.fullmatch(r'[A-Za-z0-9]{3}',channel):raise ValueError('Unsupported station/network/channel code')
        if sta in stations:raise ValueError(f'Duplicate or ambiguous station code: {sta}')
        stations.add(sta);wanted.update(f'{net}.{sta}.{channel[:2]}{c}' for c in 'ENZ')
    if not stations or len(stations)>120:raise ValueError('Station count must be 1..120')
    events=set();folders={}
    for line,f in lines(catalog):
        if len(f)!=10 or not re.fullmatch(r'[0-9]{8}',f[0]) or not re.fullmatch(r'[0-9]{1,8}',f[1]):raise ValueError(f'Invalid event.sel record at line {line}')
        if len(' '.join(f))>=98:raise ValueError(f'Event record too long at line {line}')
        eid=event_id(f[-1])
        if eid in events:raise ValueError(f'Duplicate event ID {eid}')
        value=finite(f[2:9],'event catalog')
        if not -90<=value[0]<=90 or not -180<=value[1]<=180 or value[2]<0:raise ValueError('Invalid event coordinates or depth')
        clock=f[1].zfill(8)
        origin=UTCDateTime.strptime(f[0]+clock[:6],'%Y%m%d%H%M%S')+int(clock[6:])/100
        midnight=UTCDateTime.strptime(f[0],'%Y%m%d')
        events.add(eid)
        folder=f[0] if job['mode']==0 else str(eid)
        folders[folder]=str(midnight if job['mode']==0 else origin)
    if not events or len(events)>30000:raise ValueError('Event count must be 1..30000')
    seen_pairs=set();has_pair=False
    for line,f in lines(pairs):
        if f[0]=='#':
            if len(f) not in [3,4]:raise ValueError(f'Invalid pair header at line {line}')
            a,b=map(event_id,f[1:3])
            if a not in events or b not in events:raise ValueError(f'Pair {a} {b} refers to an unknown event ID')
            if a==b:raise ValueError('An event cannot be paired with itself')
            # Pack two validated 32-bit IDs to avoid retaining a tuple and
            # two separate integer objects for every pair in large catalogs.
            key = (a << 32) | b
            if key in seen_pairs:raise ValueError(f'Duplicate event pair {a} {b}')
            seen_pairs.add(key);has_pair=True
        else:
            if not has_pair or len(f)!=5 or f[-1] not in ['P','S']:raise ValueError(f'Invalid pair observation at line {line}')
            finite(f[1:4],'pair observation')
    if len(seen_pairs)>1700000:raise ValueError('Too many event pairs')
    if not seen_pairs:raise ValueError('At least one event pair is required')
    job.update(events=len(events), stations=len(stations), pairs=len(seen_pairs))
    del seen_pairs
    current=None;observed={};pick_count=0
    for line,f in lines(phases):
        if f[0]=='#':
            if len(f)!=15:raise ValueError(f'Invalid phase header at line {line}')
            finite(f[1:-1],'phase header');current=event_id(f[-1])
        else:
            if current is None or len(f)!=4 or len(f[0])>7 or f[-1] not in ['P','S']:raise ValueError(f'Invalid phase pick at line {line}')
            travel,weight=finite(f[1:3],'phase pick')
            if not 0<travel<=172800:raise ValueError('Phase travel time must be positive and no greater than two days')
            key=(current,f[0],f[-1])
            if key in observed and observed[key]!=travel:raise ValueError(f'Conflicting duplicate phase pick: {key}')
            observed[key]=travel
            if current in events:
                pick_count += 1
    table_rows=0
    for line,f in lines(table):
        table_rows+=1
        if len(' '.join(f))>=298:raise ValueError(f'Travel-time table record too long at line {line}')
        if len(f)!=10:raise ValueError(f'Invalid travel-time table record at line {line}')
        finite(f[:8],'travel-time table')
        if max(map(len,f[8:]))>9:raise ValueError('Travel-time phase code is too long')
    if not 1<=table_rows<=100000:raise ValueError('Travel-time table must have 1..100000 rows')
    job.update(table_rows=table_rows, picks=pick_count)
    return wanted, folders


def peak_bytes():
    usage = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return usage if sys.platform == 'darwin' else usage * 1024


def worker(case, args):
    from waveforms import CACHE_BYTES, Waveforms

    job = parse(args)
    suffix = 'dylib' if sys.platform == 'darwin' else 'so'
    binary = ROOT / f'bin/libfdtcc.{suffix}'
    if not binary.is_file():
        raise ValueError('Build the kernel library first with make -C src')
    library = ct.CDLL(str(binary))
    if not hasattr(library, 'fdtcc_configure'):
        raise ValueError('Rebuild the kernel library with make -B -C src')
    budget = int(os.environ.get('FDTCC_WINDOW_MIB', '128'))
    if not 1 <= budget <= 65536:
        raise ValueError('FDTCC_WINDOW_MIB must be between 1 and 65536')
    details = os.environ.get('FDTCC_MEASUREMENTS', '1')
    if details not in ('0', '1'):
        raise ValueError('FDTCC_MEASUREMENTS must be 0 or 1')
    wanted, folders = validate(job)
    store = Waveforms(Path(job['paths'][2]), folders, wanted, job['mode'], job['delta'])
    library.fdtcc_configure.argtypes = [ct.c_size_t, ct.c_int, ct.c_int, ct.c_int, ct.c_int,
                                        ct.c_size_t, ct.c_double, ct.c_double, ct.c_double, ct.c_int]
    library.fdtcc_configure.restype = ct.c_size_t
    w = job['window']
    kernel_bytes = library.fdtcc_configure(
        budget * 1048576, job['events'], job['stations'], job['pairs'],
        job['table_rows'], job['picks'], job['delta'], w[0] + w[1], w[3] + w[4], int(details))
    memory = dict(indexed_worker_peak_bytes=peak_bytes(), estimated_kernel_bytes=kernel_bytes,
                  window_budget_bytes=budget * 1048576, record_index_payload_bytes=store.index_bytes,
                  record_cache_limit_bytes=CACHE_BYTES if store.records else 0)
    estimate = memory['indexed_worker_peak_bytes'] + kernel_bytes + memory['record_cache_limit_bytes']
    memory['estimated_worker_peak_bytes'] = estimate
    print(f'Estimated worker memory including index and window batches: {estimate / 1048576:.1f} MiB',
          flush=True)

    for alias, index in [('stations', 0), ('table', 1), ('event.sel', 3), ('dt.ct', 4), ('phase.dat', 5)]:
        (case / alias).symlink_to(job['paths'][index])
    os.chdir(case)
    errors = []
    library.fdtcc_alloc_samples.argtypes = [ct.c_int]
    library.fdtcc_alloc_samples.restype = ct.c_void_p
    reader_type = ct.CFUNCTYPE(ct.c_void_p, ct.c_char_p, ct.c_double, ct.c_double,
                               ct.POINTER(ct.c_float), ct.POINTER(ct.c_int))

    @reader_type
    def reader(name, begin, end, delta_pointer, count_pointer):
        if errors:
            return None
        try:
            result = store.cut(name.decode(), begin, end)
            if result is None:
                return None
            data, interval = result
            address = library.fdtcc_alloc_samples(len(data))
            if not address:
                raise MemoryError('Allocating an analysis window')
            ct.memmove(address, data.ctypes.data, data.nbytes)
            delta_pointer[0] = interval
            count_pointer[0] = len(data)
            return address
        except Exception as exc:
            errors.append(str(exc))
            return None

    library.fdtcc_set_reader.argtypes = [reader_type]
    library.fdtcc_set_reader.restype = None
    library.fdtcc_set_reader(reader)
    library.fdtcc_main.argtypes = [ct.c_int, ct.POINTER(ct.c_char_p)]
    library.fdtcc_main.restype = ct.c_int
    command = ['FDTCC', *job['flags'], 'stations', 'table', 'waves', 'event.sel', 'dt.ct', 'phase.dat']
    encoded = [s.encode() for s in command]
    argv = (ct.c_char_p * (len(command) + 1))(*encoded, None)
    status = library.fdtcc_main(len(command), argv)
    if errors:
        raise ValueError(errors[0])
    if status:
        return status

    measurements = 0
    for _, fields in lines('dt.cc'):
        if fields[0] == '#':
            continue
        if len(fields) != 4 or fields[-1] not in ('P', 'S'):
            raise ValueError('Invalid kernel output')
        _, cc = finite(fields[1:3], 'kernel output')
        if not 0 < cc <= 1.000001:
            raise ValueError('Invalid correlation in kernel output')
        measurements += 1
    sac_count = sum(fmt == 'SAC' for fmt in store.formats.values())
    input_format = 'MiniSEED 2'
    if sac_count:
        input_format = 'SAC' if sac_count == len(store.formats) else 'SAC + MiniSEED 2'
    memory.update(peak_worker_rss_bytes=peak_bytes(), record_cache_peak_bytes=store.cache.peak)
    report = dict(input_format=input_format, sac_files_read=sac_count, sac_files_written=0,
                  waveform_files=sorted(store.formats), waveform_window_reads=store.windows,
                  unavailable_windows=sum(store.missing.values()), window_rejections=store.missing,
                  sac_timing=store.clocks, miniseed_records_indexed=store.records,
                  miniseed_records_decoded=store.cache.decodes, record_cache_hits=store.cache.hits,
                  phase_measurements=measurements, memory=memory,
                  flags=job['flags'], sample_interval_seconds=job['delta'])
    # The kernel has already streamed the optional measurement array to the report.
    # Append fields without ever loading that array or producing a second copy.
    with Path('dt.cc.json').open('r+b') as dest:
        dest.seek(-1, os.SEEK_END)
        if dest.read(1) != b'}':
            raise ValueError('Incomplete kernel report')
        dest.seek(-1, os.SEEK_END)
        dest.write(b',\n')
        chunks = json.JSONEncoder(allow_nan=False).iterencode(report)
        if next(chunks) != '{':
            raise ValueError('Expected report metadata object')
        for chunk in chunks:
            dest.write(chunk.encode())
        dest.write(b'\n')
    print(f"Peak worker RSS: {memory['peak_worker_rss_bytes'] / 1048576:.1f} MiB")
    return 0


def publish(case, destination):
    # Serialize publishers and retain the original inodes until both renames succeed.
    directory = os.open(destination, os.O_RDONLY)
    published = []
    try:
        fcntl.flock(directory, fcntl.LOCK_EX)
        for name in ('dt.cc.json', 'dt.cc'):
            target = destination / name
            backup = case / (name + '.previous')
            if target.exists() or target.is_symlink():
                os.link(target, backup, follow_symlinks=False)
            os.replace(case / name, target)
            published.append((target, backup))
    except OSError:
        for target, backup in reversed(published):
            if backup.exists() or backup.is_symlink():
                os.replace(backup, target)
            else:
                target.unlink()
        raise
    finally:
        os.close(directory)


def run(args):
    if args in [['--help'], ['-h']]:
        print(USAGE + '\nBinary SAC and MiniSEED 2 are detected automatically. Use -F0 for daily files or -F1 for event cuts.')
        print('FDTCC_WINDOW_MIB controls the target arrival-window batch size (default 128 MiB).')
        print('FDTCC_MEASUREMENTS=0 omits per-measurement details from dt.cc.json.')
        return 0
    destination = Path.cwd()
    for name in ('dt.cc', 'dt.cc.json'):
        target = destination / name
        if target.exists() and not target.is_file():
            raise ValueError(f'Output path is not a regular file: {target}')
    with tempfile.TemporaryDirectory(prefix='.fdtcc-', dir=destination) as directory:
        result = subprocess.run([sys.executable, str(Path(__file__).resolve()), '--worker', directory, *args])
        if result.returncode:
            return max(1, result.returncode)
        publish(Path(directory), destination)
    return 0


def main(args=None):
    try:
        args = sys.argv[1:] if args is None else args
        return worker(Path(args[1]), args[2:]) if args[:1] == ['--worker'] else run(args)
    except ImportError as exc:
        print(f'FDTCC requires an ObsPy Python environment: {exc}', file=sys.stderr)
        return 1
    except (OSError, ValueError, MemoryError) as exc:
        print(f'FDTCC: {exc}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
