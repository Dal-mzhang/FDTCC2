"""Create disposable benchmark inputs in the working directory. Run outside both sources."""
import hashlib, os, sys
from pathlib import Path
import numpy as np
from obspy import read, UTCDateTime
from obspy.io.sac import SACTrace

base = Path.cwd()
demo = Path(sys.argv[1]).resolve()/'Demo'
day = '20190704'
original = demo/'waveforms'
files = sorted((original/day).glob('PB.*'))
assert len(files)==9
def folder(name):
    p=base/name
    p.mkdir(parents=True,exist_ok=True)
    return p
folder('ref')
(base/'ref/sac').symlink_to(original)
for name in ['station.dat','event.sel','dt.ct','hypoDD.pha']:
    (base/'ref'/name).symlink_to(demo/name)
(base/'ttdb').symlink_to(demo/'tt_db/ttdb.txt')
for layout in ('1','7',day):
    for fn in files:
        tr=read(str(original/layout/fn.name),format='SAC')[0]
        tr.write(str(folder('ref/ms/'+layout)/(fn.name+'.ms')),format='MSEED',encoding='FLOAT32',reclen=4096)
        source=original/layout/fn.name if fn.name.endswith('Z') else base/'ref/ms'/layout/(fn.name+'.ms')
        (folder('ref/mix/'+layout)/source.name).symlink_to(source)
# Synthetic catalog places the two cuts alternately 72 seconds apart.
# Each is aligned to the nearest 10 ms sample, with the origin at index 500.
midnight=UTCDateTime('2019-07-04')
def put(sac, layout, group):
    p=folder(group+'/sac/'+layout)/fn.name
    sac.write(str(p))
    m=folder(group+'/ms/'+layout)/(fn.name+'.ms')
    tr=sac.to_obspy_trace()
    tr.write(str(m),format='MSEED',encoding='FLOAT32',reclen=4096)
    source=p if fn.name.endswith('Z') else m
    (folder(group+'/mix/'+layout)/source.name).symlink_to(source)
    check=read(str(m),format='MSEED')[0]
    assert np.array_equal(check.data,sac.data) and check.stats.starttime==tr.stats.starttime
for fn in files:
    data=[SACTrace.read(str(original/i/fn.name)).data for i in ('1','7')]
    assert [len(a) for a in data]==[5501,5501]
    net,sta,chan=fn.name.split('.')
    attrs=dict(knetwk=net,kstnm=sta,kcmpnm=chan,delta=.01,nzyear=2019,nzjday=185,o=0.)
    whole=np.zeros(8640000,dtype='f4')
    for i in range(1200):
        origin=10+72*i
        start=(origin-5)*100
        whole[start:start+5501]=data[i%2]
        if i<120:
            clock=midnight+origin
            cut=SACTrace(**attrs,nzhour=clock.hour,nzmin=clock.minute,nzsec=clock.second,b=-5.,data=data[i%2])
            put(cut,str(i+1),'cuts')
    put(SACTrace(**attrs,b=0.,data=whole),day,'day')
    print('Prepared',fn.name,flush=True)
cat=(demo/'event.sel').read_text().splitlines()
blocks=(demo/'hypoDD.pha').read_text().split('#')[1:]
st=(demo/'station.dat').read_text().splitlines()
active=[s for s in st if s.split()[3] in ('B917','B918','B921')]
assert len(active)==3
for label,n,fanout in [('two',2,1),('cut',120,20),('sparse',1200,1),('dense',1200,50)]:
    directory=folder('jobs/'+label)
    (directory/'active').write_text('\n'.join(active)+'\n')
    (directory/'station.dat').symlink_to(demo/'station.dat')
    with (directory/'event.sel').open('w') as c, (directory/'hypoDD.pha').open('w') as p:
        for i in range(n):
            clock=midnight+10+72*i
            row=cat[i%2].split()
            row[1]=clock.strftime('%H%M%S')+'00'
            row[-1]=str(i+1)
            c.write(' '.join(row)+'\n')
            block=blocks[i%2].strip().splitlines()
            hdr=block[0].split()
            hdr[3:6]=[clock.strftime('%H'),clock.strftime('%M'),clock.strftime('%S.00')]
            hdr[-1]=str(i+1)
            p.write('# '+' '.join(hdr)+'\n'+'\n'.join(block[1:])+'\n')
    with (directory/'dt.ct').open('w') as pairs:
        for i in range(n//2):
            for off in range(fanout):
                pairs.write(f'# {2*i+1} {2*((i+off)%(n//2))+2}\n')
def manifest():
    for foldername in ['day','cuts','ref']:
        for fmt in ['sac','ms']:
            for path in sorted((base/foldername/fmt).glob('*/PB.*')):
                with path.open('rb') as f:
                    yield hashlib.file_digest(f,'sha256').hexdigest()+'  '+str(path.relative_to(base))
(base/'before.sha256').write_text('\n'.join(manifest())+'\n')
print('Hashed all waveform inputs',flush=True)
