"""Offline verification of inputs, matched masks, viewer payloads and provisional export."""
import base64
from io import BytesIO
import json
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from PIL import Image
import atlas
import native
from collar import valid
import repair
from inspection import cached
from benchmark import HERE, RESULTS
from scorecard import main as scorecard
from villa_cli import EXE, SHA256


def converter(folder):
    with tempfile.TemporaryDirectory(dir=HERE) as root:
        path=Path(root)/'check.obj'
        subprocess.run([str(EXE),str(folder),str(path),'--no-inpaint','--normalize-uv'],
                       check=True,capture_output=True,timeout=90,
                       creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        rows=path.read_text().splitlines()
        xyz=np.fromstring(' '.join(r[2:] for r in rows if r.startswith('v ')),sep=' ').reshape(-1,3)
        uv=np.fromstring(' '.join(r[3:] for r in rows if r.startswith('vt ')),sep=' ').reshape(-1,2)
        grid=repair.load(folder)
        col,row=np.rint(uv*(np.array(grid.shape[1::-1])-1)).astype(int).T
        indices=np.ravel_multi_index((row,col),grid.shape[:2])
        assert len(xyz)==len(uv)==len(np.unique(indices))
        np.testing.assert_array_equal(grid[row,col],xyz.astype('f4'))
        return indices


def roundtrip(group):
    assert repair.digest(EXE)==SHA256
    if group=='PHerc0814':
        source=HERE/'data/extra/PHerc0814-20250926051122.tifxyz'
        trial=HERE/'private/guard-0814/provisional/provisional.tifxyz'
        if not trial.exists():
            from guard import screen
            screen(source,HERE/'data/ct/PHerc0814',HERE/'private/guard-0814',True)
        count=154
    else:
        source=HERE/'data/extra/PHerc0009B-20250919064353.tifxyz'
        trial=HERE/'private/PHerc0009B-screened/PHerc0009B-screened.tifxyz'
        count=35
    a,b=repair.load(source),repair.load(trial)
    mask=valid(b) & ~valid(a)
    assert int(mask.sum())==count
    np.testing.assert_array_equal(a[~mask],b[~mask])
    old,new=converter(source),converter(trial)
    np.testing.assert_array_equal(np.setdiff1d(new,old),np.flatnonzero(mask))
    assert not len(np.setdiff1d(old,new))
    result=dict(source_vertices=len(old),trial_vertices=len(new),new_vertices=int(mask.sum()),
                unchanged_source=True,known_f32_error=0,converter_sha256=SHA256)
    result['group']=group
    print(result)
    return result


def validate_viewer():
    total=0
    n=0
    for file in ['cuts.js','extra.js','transfer.js','paired.js']:
        raw=(HERE/'private'/file).read_text(encoding='utf8')
        items=json.loads(raw[raw.index('['):raw.rindex(']')+1])
        for r in items:
            n+=1
            assert r['center'] in {f['z'] for f in r['frames']}
            suffix='-38' if r.get('paired') else ''
            assert (HERE/'private/sections'/(r['group']+suffix+'.png')).is_file()
            for frame in r['frames']:
                with Image.open(BytesIO(base64.b64decode(frame['image'],validate=True))) as im:
                    im.verify()
                assert set(frame['strokes'])==set(r['stats'])
                total+=1
    assert n==11
    print(n,'regions and',total,'valid XY frames')


if __name__=='__main__':
    for i in atlas.SHARDS:
        atlas.shard(i)
    native.check()
    for lock in RESULTS.glob('*-ct.json'):
        group,sep,part=lock.name.removesuffix('-ct.json').partition('-')
        cached(group,sep+part)
    scorecard()
    records=[roundtrip(g) for g in ('PHerc0009B','PHerc0814')]
    (RESULTS/'roundtrip.json').write_text(json.dumps(records,indent=2)+'\n',encoding='utf8')
    if (HERE/'private/cuts.js').is_file(): validate_viewer()
