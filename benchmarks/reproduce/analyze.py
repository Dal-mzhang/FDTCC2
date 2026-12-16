import statistics, json, csv, sys, hashlib
from pathlib import Path
from collections import Counter, defaultdict
def results():
    for f in ['main','matched','scale','compressed','memory']:
        p=Path(f+'.jsonl')
        if p.exists():
            for line in p.read_text().splitlines():
                yield json.loads(line)
def summary():
    groups=defaultdict(list)
    for item in results():
        groups[item['label'],item['kind']].append(item)
    for (label,kind), group in groups.items():
        row=group[0].copy()
        elapsed=[r['seconds'] for r in group]
        row['runs']=len(group)
        row['seconds']=round(statistics.median(elapsed),5)
        row['min_s']=round(min(elapsed),5)
        row['max_s']=round(max(elapsed),5)
        for measure in ('peak_worker_MiB','launcher_MiB','cache_hits','records_decoded','cache_bytes'):
            if measure in row:row[measure]=round(statistics.median(r[measure] for r in group),2)
        row['unique_hashes']=len({r['sha256'] for r in group})
        row.pop('trial')
        yield row
def save(data,name):
    cols=list(dict.fromkeys(key for row in data for key in row))
    with open(name, 'w', newline='') as f:
        writer = csv.DictWriter(f, cols, lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
def rows(sha):
    db={}
    for line in (Path('samples')/sha).read_text().splitlines():
        fields=line.split()
        if fields[0]=='#':a,b=fields[1:3]
        else:
            station,dt,cc,phase=fields
            key=(a,b,station,phase)
            assert key not in db
            db[key]=(round(float(dt)*10000),round(float(cc)*100))
    return db
def compare(first,second):
    if first['sha256']==second['sha256']:return (first['rows'],first['rows'],0,0,0,0,0,0)
    a,b=rows(first['sha256']),rows(second['sha256'])
    common=a.keys()&b.keys()
    dt=Counter(abs(a[k][0]-b[k][0]) for k in common)
    cc=Counter(abs(a[k][1]-b[k][1]) for k in common)
    return (len(common),sum(a[k]==b[k] for k in common),len(a)-len(common),len(b)-len(common),
            len(common)-dt[0],max(dt,default=0)/10000,len(common)-cc[0],max(cc,default=0)/100)
if __name__=='__main__':
    data=list(summary())
    for r in data:
        print(r['label'],r['kind'],r['runs'],r['seconds'],r['rows'],r['sha256'][:7],r.get('peak_worker_MiB',''),r['unique_hashes'])
    if '--save' in sys.argv:
        save(data,'summary.csv')
        save(list(results()),'trials.csv')
        checks=[]
        index={(r['label'],r['kind']):r for r in data}
        for (label,kind),r in index.items():
            if kind=='SAC':continue
            local=index.get((label,'SAC'))
            if local is None:continue
            keys=['common_rows','identical_rows','other_only','local_only','dt_changed','max_abs_dt_s','cc_changed','max_abs_cc']
            row=dict(label=label,other_version=kind,byte_identical=r['sha256']==local['sha256'])
            row.update(zip(keys,compare(r,local)))
            checks.append(row)
        save(checks,'agreement.csv')
        comparison=[]
        for label in dict.fromkeys(r['label'] for r in data):
            if label=='memory':continue
            for kind in ['SAC','MiniSEED','Mixed']:
                row=index.get((label,kind))
                if not row:continue
                old=index.get((label,'Before'+kind))
                original=index.get((label,'MinLiu'))
                record=dict(label=label,kind=kind,pairs=row['pairs'],threads=row['threads'],
                            rows=row['rows'],new_s=row['seconds'],new_worker_MiB=row['peak_worker_MiB'])
                if old:
                    record.update(before_s=old['seconds'],before_worker_MiB=old['peak_worker_MiB'],
                                  before_div_new=round(old['seconds']/row['seconds'],3),
                                  percent_less_time=round((1-row['seconds']/old['seconds'])*100,2))
                if original:
                    record.update(original_s=original['seconds'],new_div_original=round(row['seconds']/original['seconds'],3),
                                  identical_to_original=(original['sha256']==row['sha256']))
                comparison.append(record)
        save(comparison,'comparison.csv')
