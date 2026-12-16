"""Generate equivalent SAC, MiniSEED and mixed inputs from the demo."""
from pathlib import Path
from obspy import read, Stream
ROOT=Path(__file__).resolve().parents[1]
DEMO=ROOT/'Demo'
OPTIONS=['-B2/8','-C1/1/1','-W0.2/1.0/0.3/0.5/1.5/0.5','-D0.01/0.7/1/2','-G3/20/0.02/2']
def fixture(case, mode, fmt='mseed'):
    assert fmt in ('sac', 'mseed', 'mixed')
    for folder in (['1','7'] if mode else ['20190704']):
        dest=case/'waves'/folder
        dest.mkdir(parents=True)
        stream = Stream()
        for path in sorted((DEMO/'waveforms/20190704').glob('*.mseed')):
            stream += read(str(path), format='MSEED')
        bundle = Stream()
        for i, tr in enumerate(stream):
            if fmt == 'mseed' or (fmt == 'mixed' and i % 2 == int(folder == '7')):
                bundle += tr
                continue
            if i % 2:
                # Arbitrary filename, identity supplied by big-endian headers.
                tr.write(str(dest / f'trace-{i}.SAC'), format='SAC', byteorder='>')
            else:
                name = f'{tr.stats.network}.{tr.stats.station}.{tr.stats.channel}'
                tr.stats.network = ''
                tr.write(str(dest / name), format='SAC', byteorder='<')
        if bundle:
            bundle.write(str(dest/'bundle.ms'),format='MSEED',encoding='FLOAT32',reclen=512)
if __name__=='__main__':
    import subprocess,sys
    raise SystemExit(subprocess.call([sys.executable,str(ROOT/'tests/test_release.py')]))
