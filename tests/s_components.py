"""Exercise component selection with MiniSEED or SAC versions of the demo."""
import argparse
from itertools import combinations, product
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
from obspy import Stream,read

ROOT=Path(__file__).resolve().parents[1]
DEMO=ROOT/'Demo'
EXE=ROOT/'bin/FDTCC'
SETS=[''.join(s) for n in range(4) for s in combinations('ENZ',n)]
SOURCE=read(str(DEMO/'waveforms/20190704/PB.B917.mseed'),format='MSEED')

def write_inputs(case,mode,available,fmt,duplicate=None,zero=None):
    folders=['20190704'] if mode==0 else ['1','7']
    for channels,folder in zip(available,folders):
        dest=case/'waveforms'/folder;dest.mkdir(exist_ok=True,parents=True)
        path=dest/'station.mseed';path.unlink(missing_ok=True)
        for previous in dest.glob('*.sac'):
            previous.unlink()
        stream=Stream()
        for comp in channels:
            source_comp=duplicate if duplicate and comp in 'EN' else comp
            tr=SOURCE.select(component=source_comp)[0].copy();tr.stats.channel='EH'+comp
            if zero==(folder,comp):tr.data=np.zeros(len(tr),dtype=np.float32)
            if fmt == 'sac':
                tr.write(str(dest / f'{tr.id}.sac'), format='SAC')
            else:
                stream+=tr
        if stream:stream.write(str(path),format='MSEED',encoding='FLOAT32')

def run(case,mode,band,snr=-1,threads=2,cc=.01,expected_s=None):
    args=[sys.executable,str(EXE),f'-F{mode}',f'-B{band}','-C1/1/1',
        '-W0.2/1.0/0.3/0.5/1.5/0.5',f'-D0.01/{cc}/{snr}/2',
        '-G3/20/0.02/2','station.dat','ttdb.txt','waveforms','event.sel','dt.ct','hypoDD.pha']
    # A no-shared-component case still needs one recognized channel for the
    # input reader; B918 supplies it but is not in this case's station list.
    # Both empty inputs are checked separately as a clean validation error.
    proc=subprocess.run(args,cwd=case,capture_output=True,text=True,
        env={**os.environ,'OMP_NUM_THREADS':str(threads)},timeout=30)
    folders=['20190704'] if mode==0 else ['1','7']
    if not any(p for folder in folders for p in (case/'waveforms'/folder).iterdir()):
        assert proc.returncode!=0 and 'No matching MiniSEED or SAC' in proc.stderr
        return {}
    assert proc.returncode==0,proc.stderr
    measured = {f[3]:tuple(map(float,f[1:3])) for row in (case/'dt.cc').read_text().splitlines()
                if (f:=row.split())[0]=='B917'}
    report = json.loads((case/'dt.cc.json').read_text())
    assert len(report['measurements']) == len(measured)
    for item in report['measurements']:
        assert item['phase'] in measured and item['station'] == 'B917'
        assert (item['event1'], item['event2']) == (1, 7)
        assert item['components'] == ('Z' if item['phase'] == 'P' else expected_s or 'EN')
        assert all(math.isfinite(item[key]) and item[key] > snr for key in ['snr1', 'snr2'])
    for phase in ('P', 'S'):
        assert sum(report['rejections'][phase].values()) == int(phase not in measured)
    return measured

def test(case, fmt='mseed'):
    for name in ['dt.ct','hypoDD.pha','station.dat']:
        rows=(DEMO/name).read_text().splitlines()
        (case/name).write_text('\n'.join(r for r in rows if 'B917' in r or r.startswith('#'))+'\n')
    (case/'ttdb.txt').symlink_to(DEMO/'tt_db/ttdb.txt')
    (case/'event.sel').write_bytes((DEMO/'event.sel').read_bytes())
    checks=0
    for mode,band in product([0,1],['-1/-1','2/8']):
        controls={}
        for key in ['EN','E','N','Z']:
            write_inputs(case,mode,('ENZ','ENZ'),fmt,duplicate=None if key=='EN' else key)
            actual=run(case,mode,band);controls[key]=actual['S'];expected_p=actual['P']
        assert controls['E']!=controls['N'] and controls['Z']!=controls['E']
        configurations=product(SETS,repeat=2) if mode else ((x,x) for x in SETS)
        for left,right in configurations:
            # Clear the other mode's directories so absent channels cannot leak
            # from a prior configuration.
            write_inputs(case,mode,(left,right),fmt)
            shared=set(left)&set(right)
            selected=next((key for key in ['EN','E','N','Z'] if set(key)<=shared),None)
            expected={'S':controls[selected]} if selected else {}
            if 'Z' in shared:expected['P']=expected_p
            actual=run(case,mode,band,expected_s=selected)
            assert actual==expected,(mode,band,left,right,actual,expected)
            checks+=1
    for channels,bad in [('ENZ','E'),('ENZ','N'),('EZ','E'),('NZ','N'),('Z','Z')]:
        for folder in ['1','7']:
            write_inputs(case,1,(channels,channels),fmt,zero=(folder,bad))
            actual=run(case,1,'-1/-1')
            assert 'S' not in actual and ('P' in actual)==(bad!='Z'),(channels,folder,bad,actual)
            report = json.loads((case/'dt.cc.json').read_text())
            assert report['rejections']['S']['undefined_snr'] == 1
            checks+=1
    for channels in ['ENZ','E','N','Z']:
        write_inputs(case,1,(channels,channels),fmt)
        assert run(case,1,'-1/-1',snr=1e20)=={}
        report = json.loads((case/'dt.cc.json').read_text())
        assert report['rejections']['S']['below_snr'] == 1
        checks+=1
    label = 'SAC' if fmt == 'sac' else 'MiniSEED'
    print(f'Passed {checks} {label} component-selection cases.',flush=True)

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', nargs='?', type=Path, default=EXE)
    parser.add_argument('--format', choices=['mseed', 'sac'], default='mseed')
    args = parser.parse_args()
    EXE = args.executable.resolve()
    with TemporaryDirectory(prefix='fdtcc-components-') as directory:
        test(Path(directory), args.format)
