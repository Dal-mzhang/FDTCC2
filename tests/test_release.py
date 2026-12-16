"""Portable SAC and MiniSEED release tests. Run with the active ObsPy interpreter."""
import argparse
import concurrent.futures
import itertools
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import traceback

import numpy as np
from obspy import read,Stream
import support as s
from native_reads import native_record_reads

ROOT=s.ROOT

def bundle(case):return case/'waves/7/bundle.ms'

def format_parity(mode, fmt):
    with s.fixture(mode, fmt) as case:
        paths = [p for p in (case/'waves').rglob('*') if p.is_file()]
        original = {p: p.read_bytes() for p in paths}
        expected = (ROOT/'Demo/dt.cc').read_bytes()
        assert s.success(case, mode=mode) == expected
        report = json.loads((case/'dt.cc.json').read_text())
        assert report['input_format'] == ('SAC' if fmt == 'sac' else 'SAC + MiniSEED 2')
        assert report['sac_files_read'] == sum(p.name != 'bundle.ms' for p in paths)
        assert report['sac_files_written'] == 0
        assert set(report['waveform_files']) == {str(p.resolve()) for p in paths}
        assert report['phase_measurements'] == 5
        assert all(p.read_bytes() == data for p, data in original.items())
        check_report(case, report)


def check_report(case, report):
    assert report['waveform_reader'] == 'native'
    expected = []
    for line in (case/'dt.cc').read_text().splitlines():
        fields = line.split()
        if fields[0] == '#':
            first, second = map(int, fields[1:3])
        else:
            expected.append((first, second, fields[0], fields[3]))
    rows = report['measurements']
    assert [(r['event1'], r['event2'], r['station'], r['phase']) for r in rows] == expected
    assert len(rows) == report['phase_measurements']
    assert all(r['components'] == ('Z' if r['phase'] == 'P' else 'EN') for r in rows)
    assert all(r['snr1'] > 1 and r['snr2'] > 1 for r in rows)
    assert sum(report['window_rejections'].values()) == report['unavailable_windows']
    pairs = sum(line.startswith('#') for line in (case/'dt.ct').read_text().splitlines())
    stations = len((case/'station.dat').read_text().splitlines())
    for phase in ('P', 'S'):
        accepted = sum(r['phase'] == phase for r in rows)
        assert accepted + sum(report['rejections'][phase].values()) == pairs * stations
    memory = report['memory']
    assert memory['estimated_worker_peak_bytes'] >= memory['indexed_worker_peak_bytes'] > 0
    assert memory['peak_worker_rss_bytes'] > 0
    assert memory['record_cache_peak_bytes'] <= memory['record_cache_limit_bytes']
    if report['miniseed_records_indexed']:
        assert 0 < report['miniseed_records_decoded'] < report['miniseed_records_indexed']


def shared_sac_directory(file_links=False):
    with s.fixture(0, 'sac') as case:
        daily = case/'waves/20190704'
        for path in daily.iterdir():
            tr = read(str(path), format='SAC')[0]
            tr.stats.sac.o = 0.
            tr.write(str(path), format='SAC')
        for event in ('1', '7'):
            dest = case/'waves'/event
            if file_links:
                dest.mkdir()
                for path in daily.iterdir():
                    (dest/path.name).symlink_to(path)
            else:
                dest.symlink_to(daily, target_is_directory=True)
        assert s.success(case, mode=1) == (ROOT/'Demo/dt.cc').read_bytes()
        report = json.loads((case/'dt.cc.json').read_text())
        assert report['sac_files_read'] == 9
        assert report['sac_timing'] == {'utc': 9}


def relative_sac(mode):
    from obspy.io.sac import SACTrace
    from obspy import UTCDateTime
    with s.fixture(mode, 'sac') as case:
        for path in (case/'waves').glob('*/*'):
            sac = SACTrace.read(str(path))
            base = {'1': '2019-07-04T17:02:55.42', '7': '2019-07-04T17:09:20.20',
                    '20190704': '2019-07-04T00:00:00'}[path.parent.name]
            # Keep a nonzero O and remove all six absolute NZ fields.
            sac.o = UTCDateTime(base) - sac.reftime
            order = sac.byteorder
            sac.write(str(path), byteorder=order)
            with path.open('r+b') as stream:
                stream.seek(280)
                stream.write(struct.pack(('<' if order == 'little' else '>') + '6i', *([-12345]*6)))
        assert s.success(case, mode=mode) == (ROOT/'Demo/dt.cc').read_bytes()
        report = json.loads((case/'dt.cc.json').read_text())
        assert report['sac_timing'] == ({'event_relative': 18} if mode else {'midnight_relative': 9})


def batched_pairs(fmt):
    with s.fixture(0, fmt) as case:
        catalog = (case/'event.sel').read_text().splitlines()
        phases = (case/'hypoDD.pha').read_text().splitlines()
        events, picks, pairs = [], [], []
        for offset in (0, 10, 20):
            for row in catalog:
                body, eid = row.rsplit(None, 1)
                events.append(f'{body} {int(eid) + offset}')
            for row in phases:
                if row.startswith('#'):
                    body, eid = row.rsplit(None, 1)
                    row = f'{body} {int(eid) + offset}'
                picks.append(row)
            pairs.append(f'# {offset+1} {offset+7}')
        for filename, rows in [('event.sel', events), ('hypoDD.pha', picks), ('dt.ct', pairs)]:
            (case/filename).write_text('\n'.join(rows) + '\n')
        runs = []
        for budget, threads in [('1', '4'), ('128', '1')]:
            env = {**os.environ, 'FDTCC_WINDOW_MIB': budget, 'OMP_NUM_THREADS': threads}
            proc = subprocess.run(s.command(case, mode=0), cwd=case, env=env, capture_output=True, timeout=30)
            assert proc.returncode == 0, proc.stderr
            report = json.loads((case/'dt.cc.json').read_text())
            check_report(case, report)
            assert report['phase_measurements'] == 15
            assert report['batches'] == (3 if budget == '1' else 1)
            if fmt == 'mseed':
                assert report['record_cache_hits'] > 0
            runs.append(((case/'dt.cc').read_bytes(), report['measurements'], report['rejections']))
        assert runs[0] == runs[1]


def bounded_cache():
    sys.path.insert(0, str(ROOT/'python'))
    try:
        from waveforms import RecordCache, mseed_runs
        path = ROOT/'Demo/waveforms/20190704/PB.B917.mseed'
        run = mseed_runs(path, {'PB.B917.EHZ'}, .01)[('PB','B917','','EHZ')][0]
    finally:
        sys.path.pop(0)
    expected = read(str(path)).select(channel='EHZ')[0].data
    cache = RecordCache(limit=1024)
    for start in (17, 11000, 17):
        np.testing.assert_array_equal(run.samples(start, 800, cache), expected[start:start+800])
    assert 0 < cache.peak <= 1024
    assert cache.decodes > len(cache.records)


def compact_report(fmt):
    with s.fixture(0, fmt) as case:
        before = set(case.rglob('*'))
        baseline = s.success(case, mode=0)
        full = json.loads((case/'dt.cc.json').read_text())
        env = {**os.environ, 'FDTCC_MEASUREMENTS': '0'}
        proc = subprocess.run(s.command(case, mode=0), cwd=case, env=env, capture_output=True, timeout=30)
        assert proc.returncode == 0, proc.stderr
        compact = json.loads((case/'dt.cc.json').read_text())
        assert (case/'dt.cc').read_bytes() == baseline == (ROOT/'Demo/dt.cc').read_bytes()
        assert 'measurements' not in compact and len(full['measurements']) == compact['phase_measurements']
        assert full['rejections'] == compact['rejections']
        assert set(case.rglob('*')) - before == {case/'dt.cc', case/'dt.cc.json'}
        for key, value in [('FDTCC_WINDOW_MIB', '0'), ('FDTCC_MEASUREMENTS', 'yes')]:
            proc = subprocess.run(s.command(case, mode=0), cwd=case, env={**os.environ, key: value},
                                  capture_output=True, timeout=30)
            assert proc.returncode != 0 and key.encode() in proc.stderr
            assert json.loads((case/'dt.cc.json').read_text()) == compact
            assert (case/'dt.cc').read_bytes() == baseline


def publication_rollback():
    sys.path.insert(0, str(ROOT/'python'))
    try:
        from fdtcc import publish
    finally:
        sys.path.pop(0)
    with tempfile.TemporaryDirectory() as root:
        destination = Path(root)
        stage = destination/'stage'
        stage.mkdir()
        for name in ('dt.cc', 'dt.cc.json'):
            (destination/name).write_text('previous ' + name)
        # Simulate failure of the second rename, after replacing the report.
        (stage/'dt.cc.json').write_text('new report')
        try:
            publish(stage, destination)
        except FileNotFoundError:
            pass
        else:
            raise AssertionError('Missing dt.cc must fail publication')
        for name in ('dt.cc', 'dt.cc.json'):
            assert (destination/name).read_text() == 'previous ' + name


def sac_rejection(kind):
    with s.fixture() as case:
        path = bundle(case)
        stream = read(str(path), format='MSEED')
        tr = stream[0]
        if kind != 'duplicate_format':
            stream.remove(tr)
            stream.write(str(path), format='MSEED')
        if kind == 'wrong_interval':
            tr.stats.delta = .02
        if kind == 'nonfinite':
            tr.data[0] = np.nan
        sac = path.with_name('input.sac')
        tr.write(str(sac), format='SAC', byteorder='<')
        if kind == 'truncated':
            sac.write_bytes(sac.read_bytes()[:-4])
        fields = {'partial_clock': (0, -12345), 'bad_day': (1, 367), 'uneven': (35, 0)}
        if kind in fields:
            word, value = fields[kind]
            with sac.open('r+b') as src:
                src.seek(280 + word * 4)
                src.write(struct.pack('<i', value))
        previous = [case/'dt.cc', case/'dt.cc.json']
        for output in previous:
            output.write_bytes(b'previous')
        result = s.invoke(case)
        messages = dict(duplicate_format='Both SAC and MiniSEED', wrong_interval='Incompatible sample interval',
                        nonfinite='Nonfinite', truncated='Cannot read',
                        partial_clock='Incomplete SAC reference clock',
                        bad_day='Invalid SAC Julian day', uneven='evenly sampled')
        assert result.returncode and messages[kind] in result.stderr, result.stderr
        assert all(output.read_bytes() == b'previous' for output in previous)


def split_and_gap(cut,gap,retained,fmt='mseed'):
    with s.fixture() as case:
        baseline=s.success(case);path=bundle(case);stream=read(str(path),format='MSEED')
        tr=stream.select(station='B918',channel='EHZ')[0];others=stream.copy();others.remove(others.select(id=tr.id)[0])
        if not retained:
            from obspy import UTCDateTime
            origin=UTCDateTime('2019-07-04T17:09:20.20')
            cut=round((origin+4.6652-tr.stats.starttime)*tr.stats.sampling_rate)-3
        def section(start,stop):
            part=tr.copy();part.data=part.data[start:stop].copy();part.stats.starttime+=start*part.stats.delta;return part
        if fmt == 'sac':
            others.write(str(path), format='MSEED', reclen=512)
            section(0, cut).write(str(path.with_name('part1.sac')), format='SAC')
            section(cut+gap, len(tr)).write(str(path.with_name('part2.sac')), format='SAC')
        else:
            (others+section(0,cut)).write(str(path),format='MSEED',reclen=512)
            section(cut+gap,len(tr)).write(str(path.with_name('part2.ms')),format='MSEED',reclen=512)
        result=s.success(case)
        if not retained:
            report = json.loads((case/'dt.cc.json').read_text())
            assert report['window_rejections']['gap'] == 1
        filtered=b''.join(row for row in baseline.splitlines(keepends=True)
            if not (row.split()[0]==b'B918' and row.split()[-1]==b'P'))
        assert result==(baseline if retained else filtered),(cut,gap,result,baseline)

def negative_mutation(kind):
    def mutate(case):
        if kind=='location':
            tr=read(str(bundle(case)),format='MSEED')[0].copy();tr.stats.location='02'
            tr.write(str(bundle(case).with_name('other_location.ms')),format='MSEED')
        elif kind=='overlap':
            tr=read(str(bundle(case)),format='MSEED')[0].copy();tr.data=tr.data+1
            tr.write(str(bundle(case).with_name('bad_overlap.ms')),format='MSEED')
        elif kind=='nonfinite_samples':
            stream=read(str(bundle(case)),format='MSEED');stream[0].data[1200]=np.nan
            stream.write(str(bundle(case)),format='MSEED',encoding='FLOAT32')
        elif kind=='corrupt_file':(bundle(case).with_name('bad.mseed')).write_bytes(b'not a MiniSEED record')
        elif kind=='duplicate_station':
            p=case/'station.dat';p.write_text(p.read_text()+p.read_text().splitlines()[0]+'\n')
        elif kind=='duplicate_phase':
            p=case/'hypoDD.pha';p.write_text(p.read_text()+'B918 999 1 P\nB918 998 1 P\n')
        elif kind=='self_pair':(case/'dt.ct').write_text('# 1 1\n')
        elif kind=='empty_pairs':(case/'dt.ct').write_text('')
        elif kind=='ascii_numeric_underscore':
            p=case/'station.dat';p.write_text(p.read_text().replace('0.908','0.9_08'))
        elif kind=='invalid_sac':
            (bundle(case).with_name('invalid.sac')).write_bytes(bytes(632))
        elif kind=='truncated_file':
            p=bundle(case);p.write_bytes(p.read_bytes()[:40])
        else:raise ValueError(kind)
    return s.negative(kind,mutate=mutate)

def defaults_and_switches():
    with s.fixture() as case:
        reference=s.success(case)
        (case/'phase.dat').write_bytes((case/'hypoDD.pha').read_bytes())
        for bits in itertools.product([0,1],repeat=3):
            opts=[x for x in s.fixtures.OPTIONS if not x.startswith('-C')]
            args=[sys.executable,str(ROOT/'bin/FDTCC'),'-F1',*opts,'-C'+'/'.join(map(str,bits)),
                  'station.dat','ttdb.txt','waves']
            args += [name for use,name in zip(bits,['event.sel','dt.ct','phase.dat']) if use]
            proc=subprocess.run(args,cwd=case,capture_output=True,text=True,timeout=20)
            assert proc.returncode==0,(bits,proc.stderr)
            assert (case/'dt.cc').read_bytes()==reference

def absolute_paths_with_spaces():
    with s.fixture() as case:
        expected=s.success(case)
        with tempfile.TemporaryDirectory(prefix='FDTCC path with spaces ') as directory:
            dest=Path(directory)/('long path '+('x'*90));shutil.copytree(case,dest)
            args=s.command(dest)
            args[-6:]=[str(dest/x) for x in ['station.dat','ttdb.txt','waves','event.sel','dt.ct','hypoDD.pha']]
            proc=subprocess.run(args,cwd=dest,capture_output=True,text=True,timeout=20)
            assert proc.returncode==0,proc.stderr
            assert (dest/'dt.cc').read_bytes()==expected

def parallel_runs():
    with s.fixture() as a,s.fixture() as b:
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            results=list(pool.map(s.success,[a,b]))
        assert results[0]==results[1]==(ROOT/'Demo/dt.cc').read_bytes()

def no_waveform_staging():
    with s.fixture() as case:
        temp=case/'tmp';temp.mkdir()
        proc=subprocess.run(s.command(case),cwd=case,capture_output=True,text=True,
            env={**os.environ,'TMPDIR':str(temp),'OMP_NUM_THREADS':'2'},timeout=20)
        assert proc.returncode==0,proc.stderr
        assert not list(temp.glob('fdtcc-*')),'FDTCC processing directory was not cleaned'
        report=json.loads((case/'dt.cc.json').read_text())
        assert report['input_format']=='MiniSEED 2' and report['sac_files_read']==report['sac_files_written']==0
        assert len(report['waveform_files'])==2
        assert all(p.suffix.lower() not in ['.sac'] for p in case.rglob('*'))
        assert not list(case.glob('.fdtcc-*'))
        # Inspect an actual worker directory before the launcher removes it.
        stage = case/'stage'
        stage.mkdir()
        cmd = [sys.executable, str(ROOT/'python/fdtcc.py'), '--worker', str(stage), *s.command(case)[2:]]
        proc = subprocess.run(cmd, cwd=case, capture_output=True, text=True, timeout=20)
        assert proc.returncode == 0, proc.stderr
        assert {p.name for p in stage.iterdir() if not p.is_symlink()} == {'dt.cc', 'dt.cc.json'}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report',type=Path,help='optional JSON results file')
    args=parser.parse_args();records=[]
    def check(name,fn):
        started=time.monotonic()
        try:
            details=fn();record=dict(name=name,passed=True,details=details)
        except Exception:
            record=dict(name=name,passed=False,error=traceback.format_exc())
        record['seconds']=round(time.monotonic()-started,3);records.append(record)
        print(('PASS ' if record['passed'] else 'FAIL ')+name,flush=True)
        if not record['passed']:print(record['error'],flush=True)
    for mode in [0,1]:
        for threads in [1,4]:check(f'python_demo_mode{mode}_threads{threads}',lambda m=mode,t=threads:s.demo(m,t))
        for fmt in ('sac', 'mixed'):
            check(f'{fmt}_reference_mode{mode}', lambda m=mode, f=fmt: format_parity(m, f))
        check(f'sac_timing_mode{mode}', lambda m=mode: s.synthetic(m, .001, .02, -.04, encoding='SAC'))
    for kind in ('duplicate_format', 'wrong_interval', 'nonfinite', 'truncated',
                 'partial_clock', 'bad_day', 'uneven'):
        check(f'sac_{kind}', lambda k=kind: sac_rejection(k))
    check('sac_shared_directory_utc', shared_sac_directory)
    check('sac_shared_file_utc', lambda: shared_sac_directory(True))
    check('legacy_daily_sac', lambda: relative_sac(0))
    check('legacy_event_sac', lambda: relative_sac(1))
    check('native_record_reads', native_record_reads)
    check('bounded_record_cache', bounded_cache)
    check('publication_rollback', publication_rollback)
    for fmt in ('sac', 'mseed', 'mixed'):
        check(f'batches_{fmt}', lambda f=fmt: batched_pairs(f))
        check(f'compact_report_{fmt}', lambda f=fmt: compact_report(f))
    check('demo_invalid_arguments_and_dry_run',s.demo_invalid)
    check('catalog_phase_order_and_thread_invariance',s.order_invariance)
    check('identical_partial_overlap',s.overlap_identical)
    for cut,gap,retained in [(2000,0,True),(2000,1,True),(965,15,False)]:
        check(f'split_cut{cut}_gap{gap}',lambda c=cut,g=gap,r=retained:split_and_gap(c,g,r))
        check(f'sac_split_cut{cut}_gap{gap}',lambda c=cut,g=gap,r=retained:split_and_gap(c,g,r,'sac'))
    negatives={
      'incomplete_window':{'-W':'-W0.2/1'},'incomplete_thresholds':{'-D':'-D0.01/0.7'},
      'nan_threshold':{'-D':'-D0.01/nan/1/2'},'correlation_above_one':{'-D':'-D0.01/1.2/1/2'},
      'negative_max_time':{'-D':'-D0.01/0.7/1/-2'},'reversed_bandpass':{'-B':'-B8/2'},
      'bandpass_nyquist':{'-B':'-B2/50'},'mixed_disabled_bandpass':{'-B':'-B-1/8'},
      'nan_bandpass':{'-B':'-Bnan/8'},'trailing_option_junk':{'-W':'-W0.2/1/0.3/0.5/1.5/0.5junk'},
      'underscore_option':{'-D':'-D0.0_1/0.7/1/2'},'zero_interval':{'-D':'-D0/0.7/1/2'},
      'wrong_grid_spacing':{'-G':'-G3/20/0.03/2'}}
    for name,flags in negatives.items():check(name,lambda n=name,f=flags:s.negative(n,flags=f))
    for kind in ['location','overlap','nonfinite_samples','corrupt_file','duplicate_station',
                 'duplicate_phase','self_pair','empty_pairs','ascii_numeric_underscore','invalid_sac','truncated_file']:
        check(kind,lambda k=kind:negative_mutation(k))
    check('off_sample_grid',lambda:s.negative('offgrid',mutate=s.mismatch_grid))
    check('conflicting_sample_rates',lambda:s.negative('rate',mutate=s.mismatch_rate))
    check('duplicate_catalog_id',lambda:s.negative('duplicate',mode=0,mutate=lambda c:s.change_catalog(c,True)))
    check('unknown_pair_id',lambda:s.negative('unknown',mutate=lambda c:(c/'dt.ct').write_text('# 101 7\n')))
    check('nonfinite_travel_times',lambda:s.negative('table',mutate=s.nan_table))
    for mode in [0,1]:
        for delta in [.001,.002,.004,.005,.01,.02]:check(f'midnight_timing_mode{mode}_delta{delta}',lambda m=mode,d=delta:s.synthetic(m,d,.02,-.04))
        for encoding in ['STEIM1','STEIM2','INT32','FLOAT32','FLOAT64']:check(f'encoding_{encoding}_mode{mode}',lambda m=mode,e=encoding:s.synthetic(m,.01,.02,-.04,encoding=e))
        for scale in [1e-25,1e25]:check(f'amplitude_{scale}_mode{mode}',lambda m=mode,a=scale:s.synthetic(m,.01,.02,-.04,amplitude_scale=a))
        for label,opts in [('filtered',dict(band='2/8')),('reversed_pair',dict(reverse=True)),
                           ('reversed_polarity',dict(flip=True)),('Z_only',dict(components='Z'))]:
            check(f'{label}_mode{mode}',lambda m=mode,o=opts:s.synthetic(m,.01,.02,-.04,**o))
        check(f'lag_endpoints_mode{mode}',lambda m=mode:s.synthetic(m,.01,.3,-.5))
        check(f'fractional_lag_mode{mode}',lambda m=mode:s.synthetic(m,.01,.025,-.035))
    check('all_C_switch_combinations',defaults_and_switches)
    check('long_paths_and_spaces',absolute_paths_with_spaces)
    check('simultaneous_runs',parallel_runs)
    check('no_SAC_staging_and_temp_cleanup',no_waveform_staging)
    report=dict(tests=len(records),passed=sum(r['passed'] for r in records),
                failed=sum(not r['passed'] for r in records),results=records)
    if args.report:args.report.write_text(json.dumps(report,indent=2)+'\n')
    print(f'{report["passed"]}/{report["tests"]} checks passed.',flush=True)
    return bool(report['failed'])

if __name__=='__main__':raise SystemExit(main())
