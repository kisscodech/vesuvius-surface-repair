"""Additional PHerc0500P2 meshes, same 2.215 µm volume, earlier and later tracing series."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import threading
from urllib.request import Request,urlopen
from cross_mesh import HERE,DATA,stem
import more
from native import BASE
GROUP='PHerc0500P2'
FRAME='20250526151718'
PIN=HERE/'cross-inputs.json'
CAP=197_000_000

def available():
    parent=json.loads(gzip.decompress(more.CAT.read_bytes()))['samples'][GROUP]
    rows=[]
    for k,g in sorted(parent['segments'].items()):
        selected=[a for a in g['data'] if a['type']=='tifxyz-transformed'
                  and a['parameters']['target_volume']==FRAME
                  and 'superseded_by' not in a.get('properties',{})]
        if len(selected)!=1:
            raise ValueError(k)
        a=selected[0]
        url=a['origins'][0]['path']
        assert url.startswith(GROUP+'/segments/') and url.endswith('.tifxyz/')
        rows.append(dict(group=GROUP,id=k,frame=FRAME,after=url,series='source' if k<'202508' else 'reference',suffix=g['suffix']))
    return rows


def size(r):
    path=DATA/(stem(r,'after')+'x.tif')
    if path.exists():
        return 0
    with urlopen(Request(BASE+r['after']+'x.tif',method='HEAD'),timeout=40) as response:
        return int(response.headers['Content-Length'])*3+2048


def download(entry):
    r,name=entry
    path=DATA/(stem(r,'after')+name)
    if not path.exists():
        with urlopen(BASE+r['after']+name,timeout=40) as f:
            n=int(f.headers['Content-Length'])
            with mutex:
                if budget[0]+n>CAP:raise ValueError('Transfer limit')
                budget[0]+=n
            blob=f.read(n)
            if len(blob)!=n:raise ValueError('Short read')
            path.write_bytes(blob)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate():
    rows=json.loads(PIN.read_text())
    for row in rows:
        if row['include']:
            for name,digest in row['sha256'].items():
                path=DATA/(stem(row,'after')+name)
                if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
                    raise ValueError('File mismatch')
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    mutex=threading.Lock()
    DATA.mkdir(exist_ok=True)
    budget=[sum(f.stat().st_size for f in DATA.glob('*'))]
    if p.parse_args().fetch:
        plan=HERE/'cross-plan.json'
        with ThreadPoolExecutor(7) as pool:
            if PIN.exists():
                rows=json.loads(PIN.read_text())
            elif plan.exists():
                rows=json.loads(plan.read_text())
            else:
                rows=available()
                sizes=list(pool.map(size,rows))
                used=budget[0]
                for row,n in zip(rows,sizes):
                    row['est_bytes']=n
                for row in sorted(rows,key=lambda a:(a['series'],a['id'])):
                    row['include']=used+row['est_bytes']<=CAP
                    if row['include']:used+=row['est_bytes']
                print('Planned',used,'bytes', Counter((r['series'],r['include']) for r in rows),flush=True)
                plan.write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
            tasks=[(r,n) for r in rows if r['include'] for n in ('meta.json','x.tif','y.tif','z.tif')]
            for (r,n),sha in zip(tasks,pool.map(download,tasks)):
                r.setdefault('sha256',{})[n]=sha
        if not PIN.exists():PIN.write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
    records=validate()
    print('Pairing', Counter((r['series'],r['include']) for r in records),'bytes',budget[0])
