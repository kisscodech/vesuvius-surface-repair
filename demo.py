"""Run the PHerc0009B #13 example. Use --fetch once to get public files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import tempfile
from urllib.request import urlopen

import numpy as np
from scipy import ndimage as ndi
import tifffile

import repair

HERE=Path(__file__).resolve().parent
SID='20250919125302'
GROUP='PHerc0009B'
BASE='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'


def retrieve(job,download):
    url,path,expected,limit=job
    if not url.startswith(BASE+GROUP+'/'):
        raise ValueError("Unexpected source")
    if not path.exists():
        if not download:
            raise FileNotFoundError(f'Use --fetch once to obtain {path.name}')
        with urlopen(url,timeout=60) as resp:
            buf=resp.read(limit+1)
        if len(buf)>limit or hashlib.sha256(buf).hexdigest()!=expected:
            raise ValueError('Unexpected file size or hash')
        path.parent.mkdir(exist_ok=True,parents=True)
        path.write_bytes(buf)
    if repair.digest(path)!=expected:
        raise ValueError(f'Input checksum mismatch at {path.name}')


def demo(download,destination):
    sources=json.loads((HERE/'extended/sources.json').read_text())
    m=next(r for r in sources if r['id']==SID and r['group']==GROUP)
    mesh=HERE/'data/extended'/(GROUP+'-'+SID+'.tifxyz')
    scan=HERE/'data/ct'/GROUP
    locks=HERE/f'results/ct-guidance/{GROUP}-test-{SID}-13.json'
    tiles=json.loads(locks.read_text())
    jobs=[(m['mesh']+k,mesh/k,m['sha256'][k],24*1024**2) for k in ['meta.json','x.tif','y.tif','z.tif']]
    for url,checksum in tiles.items():
        coords=url.split('/')[-3:]
        if not all(c.isdigit() for c in coords):
            raise ValueError('Invalid chunk key')
        jobs.append((url,scan/('_'.join(coords)+'.bin'),checksum,128**3))
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(lambda job:retrieve(job,download),jobs))
    original=repair.load(mesh)
    gap=ndi.label(~repair.valid(original),np.ones((3,3)))[0]==13
    if int(gap.sum())!=109:
        raise ValueError('Unexpected source geometry')
    with tempfile.TemporaryDirectory() as work:
        mask=Path(work)/'selection.tif'
        tifffile.imwrite(mask,gap.astype('u1'),metadata=None)
        log=repair.export(mesh,destination,mask,ct=scan,tiles=True)
    after=repair.load(destination/(destination.name+'.tifxyz'))
    np.testing.assert_array_equal(original[~gap],after[~gap])
    assert np.all(repair.valid(after[gap])) and log['changed_nodes']==109
    print('109 proposed positions. All other vertices identical. Inspect the result before use.')
    print(destination/'provenance.json')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true')
    parser.add_argument('--output',type=Path,default=HERE/'example-output')
    args=parser.parse_args()
    demo(args.fetch,args.output.resolve())
