"""Additional controlled-clock and integer STEIM2 fixtures. Run once after inputs.py."""
from pathlib import Path
import hashlib
base=Path.cwd()
root=base/'jobs/fixed'
root.mkdir(exist_ok=True)
for filename in ('active','station.dat','dt.ct'):
    (root/filename).symlink_to(base/'jobs/dense'/filename)
lines=(base/'jobs/dense/event.sel').read_text().splitlines()
with (root/'event.sel').open('w') as f:
    for i,row in enumerate(lines):
        cells=row.split()
        cells[1]=lines[i%2].split()[1]
        f.write(' '.join(cells)+'\n')
with (root/'hypoDD.pha').open('w') as f:
    for i,part in enumerate((base/'jobs/dense/hypoDD.pha').read_text().split('#')[1:]):
        hdr,other=part.split('\n',1)
        cells=hdr.split()
        cells[3:6]=['00','01','22.00'] if i%2 else ['00','00','10.00']
        f.write('# '+' '.join(cells)+'\n'+other)
import numpy as np
from obspy import read
from obspy.io.sac import SACTrace
for fmt in ('counts','steim'):
    (base/'day'/fmt/'20190704').mkdir(parents=True,exist_ok=True)
for src in sorted((base/'day/sac/20190704').glob('PB.*')):
    a=SACTrace.read(str(src))
    a.data=np.rint(a.data*1e8).astype(np.float32)
    assert np.max(np.abs(a.data))<2**24
    p=base/'day/counts/20190704'/src.name
    a.write(str(p))
    tr=a.to_obspy_trace()
    tr.data=tr.data.astype(np.int32)
    m=base/'day/steim/20190704'/(src.name+'.ms')
    tr.write(str(m),format='MSEED',encoding='STEIM2',reclen=4096)
    back=read(str(m),format='MSEED')[0]
    assert np.array_equal(back.data,read(str(p),format='SAC')[0].data)

with (base/'before.sha256').open('a') as out:
    for fmt in ('counts','steim'):
        for p in sorted((base/'day'/fmt/'20190704').glob('PB.*')):
            with p.open('rb') as f:
                print(hashlib.file_digest(f,'sha256').hexdigest()+'  '+str(p.relative_to(base)),file=out)
print('Prepared additional controls and integer STEIM2/SAC inputs')
