"""Secondary transfer test on original, coarser-scale tifxyz meshes from the public catalog."""
import argparse
import csv
import hashlib
import json
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import ndimage as ndi
import tifffile
from benchmark import HERE, run, valid

BASE = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
FILES = ['meta.json', 'x.tif','y.tif','z.tif']
PREFIXES = {
    'PHerc0343': ('20261007213123-concat_w047-w048_R5B2_z9500-11000/mesh/20261007213123-on-20250521140437-8.64um',8.64),
    'PHerc0211': ('20261028201525-crop1711-lines123-v9/mesh/20261028201525-on-20250821151803-9.362um',9.362),
    'PHerc0841': ('20260221022814-auto_grown_20260220174252405/mesh/20260221022814-on-20250821151531-9.366um',9.366),
    'PHerc0009B': ('20250919131352-auto_grown_20250919061352722_inp_hr/mesh/20250919131352-on-20250521125136-8.64um',8.64),
    'PHerc1447': ('20250502183421-auto_grown_20250502161744358/mesh/20250502183421-on-20250521151220-8.64um',8.64),
    'PHerc0814': ('20260225160055-auto_grown_20260225160055913/mesh/20260225160055-on-20260309142202-2.399um',2.399)
}
DATA = HERE / 'data/native'
LOCK = HERE / 'native-sha256.json'


def download(pair):
    name, part = pair
    path = DATA / (name + '.tifxyz') / part
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        url = BASE+name+'/segments/'+PREFIXES[name][0]+'.tifxyz/'+part
        with urlopen(url, timeout=50) as stream:
            buf = stream.read(64*1024**2+1)
            if len(buf)>64*1024**2:
                raise ValueError("Unexpected mesh file size")
            path.write_bytes(buf)
    return str(path.relative_to(DATA).as_posix()), hashlib.sha256(path.read_bytes()).hexdigest()


def fetch():
    with ThreadPoolExecutor(4) as pool:
        hashes = dict(pool.map(download, [(n,f) for n in PREFIXES for f in FILES]))
    if not LOCK.exists():
        LOCK.write_text(json.dumps(hashes, indent=2)+'\n', encoding='utf8')
    check()


def check():
    for path, checksum in json.loads(LOCK.read_text()).items():
        if hashlib.sha256((DATA/path).read_bytes()).hexdigest() != checksum:
            raise ValueError(f'Checksum mismatch for {path}')


def read(name):
    path = DATA / (name+'.tifxyz')
    return np.stack([tifffile.imread(path/(c+'.tif')) for c in 'xyz'], -1)


def samples():
    check()
    for group, (prefix, micron) in PREFIXES.items():
        grid = read(group)
        ok = valid(grid)
        rng = np.random.default_rng(20261230)
        for i in range(24):
            r = (3, 6, 10)[i%3]
            d = r+5
            available = ndi.minimum_filter(ok.astype(np.uint8), size=2*d+1,
                                           mode="constant", cval=0)
            y, x = np.where(available)
            if len(y) == 0:
                break
            k = rng.integers(len(y))
            a, b = int(y[k]), int(x[k])
            ok[a-d:a+d+1,b-d:b+d+1] = False
            yield group, dict(id=prefix.split('-')[0]+f'-{i:02}', voxel_um=micron), grid, a, b, r


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch', action='store_true')
    args = parser.parse_args()
    if args.fetch:
        fetch()
        for name in PREFIXES:
            grid = read(name)
            print(name, grid.shape, valid(grid).mean(), json.loads((DATA/(name+'.tifxyz')/'meta.json').read_text())['scale'])
    else:
        run('native', samples())
