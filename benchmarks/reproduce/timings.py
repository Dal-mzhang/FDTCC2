"""Run Min Liu's executable and previous/new FDTCC2 builds on matching inputs."""
from pathlib import Path
import argparse, os, sys, hashlib, json, tempfile, subprocess, time

base=Path.cwd()
original=['MinLiu']
before=['BeforeSAC','BeforeMiniSEED']
dual=['SAC','MiniSEED']
core=original+dual
all_kinds=original+before+dual+['Mixed']
impl={
 'MinLiu':('sac',['../original']),
 'BeforeSAC':('sac',[sys.executable,'../before/bin/FDTCC']),
 'BeforeMiniSEED':('ms',[sys.executable,'../before/bin/FDTCC']),
 'SAC':('sac',[sys.executable,'../dist/FDTCC2/bin/FDTCC']),
 'MiniSEED':('ms',[sys.executable,'../dist/FDTCC2/bin/FDTCC']),
 'Mixed':('mix',[sys.executable,'../dist/FDTCC2/bin/FDTCC'])
}
def digest(blob):
    return hashlib.sha256(blob).hexdigest()
def timed(label,kind,t,job,threads=4,snr='1',band='2/8',allsta=False,budget=128,details=1,fixed=False,meter=False,integer=False):
    mode=int(job in ('event','cut'))
    dataset='ref' if job in ('event','daily') else 'cuts' if mode else 'day'
    ctrl='ref' if dataset=='ref' else 'jobs/'+job
    if fixed:ctrl='jobs/fixed'
    sel='station.dat' if allsta or ctrl=='ref' else 'active'
    fmt, command=impl[kind]
    if integer:
        fmt={'sac':'counts','ms':'steim'}[fmt]
    args=[f'-F{mode}',f'-B{band}','-C1/1/1','-W0.2/1.0/0.3/0.5/1.5/0.5',f'-D0.01/0.7/{snr}/2','-G3/20/0.02/2',
          f'../{ctrl}/{sel}','../ttdb',f'../{dataset}/{fmt}',f'../{ctrl}/event.sel',f'../{ctrl}/dt.ct',f'../{ctrl}/hypoDD.pha']
    env={**os.environ,'OMP_NUM_THREADS':str(threads),'OMP_DYNAMIC':'FALSE','OPENBLAS_NUM_THREADS':'1','FDTCC_WINDOW_MIB':str(budget),'FDTCC_MEASUREMENTS':str(details)}
    env.pop('PYTHONPATH',None)
    with tempfile.TemporaryDirectory(dir=base) as out:
        dest=Path(out)
        if meter:
            env.update(PYTHONPATH=str(base/'meter'),FDTCC_METER_FILE=str(dest/'memory.txt'))
        start=time.perf_counter_ns()
        if kind=='MinLiu':
            # os.wait4 captures the RSS of just this process. The legacy program
            # emits only progress notes on stdout for the validated fixtures.
            with subprocess.Popen(command+args,cwd=dest,env=env,stdout=subprocess.DEVNULL) as p:
                _,status,usage=os.wait4(p.pid,0)
                p.returncode=os.waitstatus_to_exitcode(status)
        else:
            p=subprocess.run(command+args,cwd=dest,env=env,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,timeout=180)
        seconds=(time.perf_counter_ns()-start)/1e9
        if p.returncode:
            print('ERROR',label,kind,p.returncode,(p.stderr or b'')[-1000:],flush=True)
            raise RuntimeError('failed run')
        result=(dest/'dt.cc').read_bytes()
        sha=digest(result)
        count=result.count(b'\n')
        npairs=result.count(b'#')
        wanted={'event':1,'daily':1,'two':1,'cut':1200,'sparse':600,'dense':30000}[job]
        assert npairs==wanted and count>npairs,(label,kind,npairs,count)
        samples=base/'samples'
        samples.mkdir(exist_ok=True)
        if not (samples/sha).exists():(samples/sha).write_bytes(result)
        files={x.name for x in dest.iterdir() if x.name!='memory.txt'}
        record=dict(label=label,kind=kind,trial=t,workload=job,seconds=seconds,pairs=npairs,rows=count-npairs,sha256=sha,
                    events={'event':2,'daily':2,'two':2,'cut':120,'sparse':1200,'dense':1200}[job],
                    stations=49 if sel=='station.dat' else 3,mode=mode,threads=threads,snr=snr,filter=band,dt_bytes=len(result),
                    report_bytes=0,other_output_bytes=sum((dest/f).stat().st_size for f in files-{'dt.cc','dt.cc.json'}))
        if kind=='MinLiu':
            record['peak_worker_MiB']=usage.ru_maxrss/(1048576 if sys.platform=='darwin' else 1024)
        else:
            assert files=={'dt.cc','dt.cc.json'},files
            report=(dest/'dt.cc.json')
            record['report_bytes']=report.stat().st_size
            payload=report.read_bytes()
            data=json.loads(payload)
            assert data['phase_measurements']==count-npairs
            assert ('measurements' in data)==bool(details)
            if details:
                assert len(data['measurements'])==record['rows']
                # Compare results including components and SNR for the same scenario.
                # Equality is based on canonical data, independent of number formatting.
                record['measurements_sha256']=digest(json.dumps(data['measurements'],sort_keys=True,separators=(',',':'),allow_nan=False).encode())
            assert sum(sum(rej.values()) for rej in data['rejections'].values())+record['rows']==npairs*record['stations']*2
            record['rejections_sha256']=digest(json.dumps(data['rejections'],sort_keys=True).encode())
            assert sum(data['window_rejections'].values())==data['unavailable_windows']
            assert data['memory']['record_cache_peak_bytes']<=data['memory']['record_cache_limit_bytes']
            record.update(budget_MiB=budget,details=details,peak_worker_MiB=data['memory']['peak_worker_rss_bytes']/1048576,
                          batches=data['batches'],reads=data['waveform_window_reads'],records_decoded=data['miniseed_records_decoded'],
                          cache_hits=data['record_cache_hits'],cache_bytes=data['memory']['record_cache_peak_bytes'],
                          records_indexed=data['miniseed_records_indexed'])
            if meter:
                peaks={name:int(rss)/1048576 for name,rss in [line.split() for line in (dest/'memory.txt').read_text().splitlines()]}
                record.update(peak_worker_MiB=peaks['worker'],launcher_MiB=peaks['launcher'])
        print(label,kind,t,round(seconds,4),npairs,count-npairs,sha[:9],record.get('batches','-'),round(record['peak_worker_MiB'],2),flush=True)
        return record

def execute(group, repeat=3):
    def block(label,job,kinds=core,times=repeat,**opts):
        expected=set()
        diagnostics=set()
        decisions=set()
        original_hash=set()
        for t in range(1,times+1):
            shift=(t-1)%len(kinds)
            for kind in kinds[shift:]+kinds[:shift]:
                record=timed(label,kind,t,job,**opts)
                with Path(group+'.jsonl').open('a') as f:
                    f.write(json.dumps(record)+'\n')
                if kind=='MinLiu':
                    original_hash.add(record['sha256'])
                else:
                    expected.add(record['sha256'])
                    diagnostics.add(record.get('measurements_sha256'))
                    decisions.add(record['rejections_sha256'])
        assert len(expected)==1 and len(original_hash)<=1,(label,expected,original_hash)
        assert len(diagnostics)==len(decisions)==1,(label,'components, SNR, or rejection mismatch')
        if label in ('equal-event','equal-cuts','fixed-clock'):
            assert original_hash==expected,(label,'original mismatch')
    if group in ('pilot','quick','baseline'):
        kinds={'pilot':all_kinds,'quick':dual+['Mixed'],'baseline':original+before}[group]
        block(group,'dense',kinds,1)
    elif group=='main':
        block('demo-event','event',all_kinds)
        block('demo-daily','daily',all_kinds)
        block('full-single','two',all_kinds)
        block('event-files','cut',all_kinds)
        block('sparse','sparse',all_kinds)
        block('dense','dense',all_kinds)
    elif group=='matched':
        block('equal-event','event',snr='-1')
        block('equal-cuts','cut',snr='-1')
        block('equal-sparse','sparse',snr='-1')
        block('equal-dense','dense',snr='-1')
        block('fixed-clock','dense',original+before+dual,snr='-1',fixed=True)
        block('fixed-compact','dense',dual,details=0,snr='-1',fixed=True)
        block('no-filter','dense',band='-1/-1',snr='-1')
    elif group=='scale':
        block('one-thread','dense',threads=1)
        block('eight-threads','dense',threads=8)
        block('compact','dense',dual,details=0)
        block('small-budget','dense',dual,budget=4)
        block('many-missing','dense',allsta=True)
    elif group=='compressed':
        block('steim2','dense',original+before+dual,snr='-1',integer=True)
    elif group=='memory':
        block('memory','dense',original+before+dual,meter=True)
    else:raise ValueError(group)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('groups',nargs='+',choices=['pilot','quick','baseline','main','matched','scale','compressed','memory','suite'])
    cli.add_argument('--repeat',type=int,default=3)
    opts=cli.parse_args()
    for task in opts.groups:
        for group in (['main','matched','scale','compressed','memory'] if task=='suite' else [task]):
            # Do not mix samples from separate attempts.
            Path(group+'.jsonl').write_text('')
            execute(group,opts.repeat)
