"""Check unchanged input manifests, stable outputs and cross-version parity."""
from pathlib import Path
import hashlib,json
from collections import Counter, defaultdict
from analyze import summary,results

before=Path('before.sha256').read_text().splitlines()
assert len(before)==2250
for line in before:
    h,name=line.split('  ',1)
    with Path(name).open('rb') as stream:
        assert hashlib.file_digest(stream,'sha256').hexdigest()==h,name
print('PASS unchanged waveform file hashes',len(before))
raw=list(results())
stats=list(summary())
scenarios=defaultdict(set)
hashes={}
checks=defaultdict(set)
for r in raw:
    lab,kind=r['label'],r['kind']
    scenarios[lab].add(kind)
    hashes[lab,kind]=r['sha256']
    if kind!='MinLiu':
        assert not r['other_output_bytes']
        checks[lab].add((r['sha256'],r.get('measurements_sha256'),r['rejections_sha256']))
for val in set(hashes.values()):
    with (Path('samples')/val).open('rb') as src:
        assert hashlib.file_digest(src,'sha256').hexdigest()==val
assert all(r['unique_hashes']==1 for r in stats)
assert len(stats)==81 and len(scenarios)==20, (len(stats),list(scenarios))
assert all(len(g)==1 for g in checks.values()),checks
assert all(len(set(r['runs'] for r in stats if r['label']==lab))==1 for lab in scenarios)
print('PASS reproducible dt.cc for all',len(stats),'scenario and version combinations')
print('PASS consistent formats, measurement details and rejection diagnostics in',len(checks),'comparisons')
for lab in ['equal-event','equal-cuts','fixed-clock']:
    assert hashes[lab,'SAC']==hashes[lab,'MinLiu'],lab
    print('PASS identical to original in',lab)
for lab in ['equal-dense','fixed-clock','fixed-compact','many-missing','compact','small-budget','one-thread','eight-threads','memory']:
    assert hashes[lab,'SAC']==hashes['dense','SAC'],lab
for lab in ('one-thread','eight-threads','small-budget','memory'):
    assert checks[lab]==checks['dense'],lab
print('PASS controls, threads, batch sizes, missing stations and JSON details')
for label in ['dense','fixed-clock','equal-dense']:
    for k in ('MinLiu','SAC'):
        f=Path('samples')/hashes[label,k]
        lines=[line for line in f.read_text().splitlines() if line[:1]!='#']
        print(label,k,'distinct station/phase/time/CC rows',len(Counter(lines)))
# Verify each repeated synthetic pair agrees with the corresponding event-cut pair.
def groups(label,kind):
    with (Path('samples')/hashes[label,kind]).open() as src:
        rows=[]
        for line in src:
            if line.startswith('#'):
                if rows:yield tuple(rows)
                rows=[]
            else:rows.append(line)
        if rows:yield tuple(rows)
assert set(groups('dense','SAC'))==set(groups('event-files','SAC'))
assert set(groups('fixed-clock','MinLiu'))==set(groups('event-files','SAC'))
print('PASS local daily synthetic pairs match the synthetic event cuts')
assert not list(Path('.').glob('*/.fdtcc-*'))
print('PASS no residual FDTCC staging directories')
print('Measured executions excluding separate memory runs',sum(r['label']!='memory' for r in raw))
print('Separate RSS executions',sum(r['label']=='memory' for r in raw))
