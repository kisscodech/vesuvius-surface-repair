"""Inventory and restore fresh public 20-voxel original meshes."""
import sys
import argparse
import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time
from urllib.error import URLError
import numpy as np

DIR=Path(__file__).resolve().parent
sys.path.insert(0,str(DIR.parent))
import native
import more
import repair

DATA=DIR.parent/'data/extended'
RESULTS=DIR.parent/'results/extended'
LOCK=DIR/'sources.json'
GROUPS={'PHerc0814':'20250804134230','PHerc1447':'20250521151220','PHerc0009B':'20250521125136'}
MAX=690000000


def plan():
    if repair.digest(more.CAT)!=more.CAT_HASH:
        raise ValueError('Bad catalog fingerprint')
    catalog=json.loads(gzip.decompress(more.CAT.read_bytes()))['samples']
    old={r['mesh'] for r in more.checked_records()}
    for group,frame in GROUPS.items():
        s=catalog[group]
        v=s['volumes'][frame]
        ct,=[a for a in v['data'] if a['type']=='ome-zarr']
        zarr=more.origin(ct,group+'/volumes/'+frame+'-','.zarr/')
        for sid,segment in sorted(s['segments'].items()):
            for a in segment['data']:
                if a['type']!='tifxyz-transformed' or a['parameters']['target_volume']!=frame:
                    continue
                if a.get('properties',{}).get('superseded_by'):
                    continue
                mesh=more.origin(a,f"{group}/segments/{segment['long_id']}/mesh/{sid}-on-{frame}-",".tifxyz/")
                if mesh in old or (group in native.PREFIXES and mesh.endswith(native.PREFIXES[group][0]+'.tifxyz/')):
                    continue
                yield dict(group=group,frame=frame,id=sid,mesh=mesh,ct=zarr,local=f'{group}-{sid}.tifxyz',
                           voxel_um=v['properties']['pixel_size_um'],license=v['properties'].get('license'))


def save(path,items):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(items,indent=2,allow_nan=False)+'\n',encoding='utf8')
    tmp.replace(path)


def fetch():
    DATA.mkdir(parents=True,exist_ok=True)
    rows=json.loads(LOCK.read_text()) if LOCK.exists() else list(plan())
    more.DATA=DATA
    more.MAX_BYTES=MAX
    budget=more.Budget()
    def get(job):
        row,key=job
        if Path(row['local']).name!=row['local'] or not row['mesh'].startswith(native.BASE):
            raise ValueError('Unsafe input path')
        for i in range(3):
            try:
                h=budget.receive(row,key)
                if key in row.get('sha256',{}) and row['sha256'][key]!=h:
                    raise ValueError('Checksum mismatch')
                return h
            except (URLError,TimeoutError,ConnectionError):
                if i==2: raise
                time.sleep(1+i)
    with ThreadPoolExecutor(8) as pool:
        for row,h in zip(rows,pool.map(get,[(r,'meta.json') for r in rows])):
            row.setdefault('sha256',{})['meta.json']=h
            meta=json.loads((DATA/row['local']/'meta.json').read_text())
            row['scale']=meta['scale']
            if not np.allclose(row['scale'],[.05]*2):
                row['excluded']='not 20 voxels'
            if '_copy/' in row['mesh']:
                row['excluded']='copy'
        jobs=[(r,k) for r in rows if 'excluded' not in r for k in ['x.tif','y.tif','z.tif']]
        for (r,k),h in zip(jobs,pool.map(get,jobs)):
            r['sha256'][k]=h
            if k=='z.tif':
                print(r['local'],budget.used,flush=True)
                save(DATA/'partial.json',rows)
    save(LOCK,rows)
    print('received',budget.used,'excluded',[(r['local'],r['excluded']) for r in rows if 'excluded' in r])


if __name__=='__main__':
    fetch()
