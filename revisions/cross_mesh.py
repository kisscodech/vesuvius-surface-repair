"""Read a common-frame source or target at its recorded grid spacing."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
import tifffile
from scipy.spatial import cKDTree
HERE=Path(__file__).resolve().parent
DATA=HERE/'data'
sys.path.insert(0,str(HERE.parent))
import overlap
import repair


def stem(r,role):
    return f"{r['group']}-{r['id']}-{role}-"


def grid(r,role):
    return np.stack([tifffile.imread(DATA/(stem(r,role)+axis+'.tif')) for axis in 'xyz'],-1)


class Mesh(overlap.Surface):
    def __init__(self,r,role):
        assert r['group']=='PHerc0500P2' and r['frame']=='20250526151718'
        self.row=dict(r,voxel_um=2.215)
        self.grid=grid(r,role).astype(float)
        self.valid=repair.valid(self.grid)
        self.rc=np.argwhere(self.valid)
        self.tree=cKDTree(self.grid[self.valid])
        scale=json.loads((DATA/(stem(r,role)+'meta.json')).read_text())['scale']
        assert scale[0]==scale[1] and scale[0]>0
        self.step=1./scale[0]


class Chart:
    """Keep distances in native voxels and express edge and area checks in 20-step units."""
    def __init__(self,mesh):
        self.valid=mesh.valid
        self.grid=mesh.grid*(20./mesh.step)
        self.match=mesh.match


def dump(name,records):
    with (HERE/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in records for k in r)))
        w.writeheader()
        w.writerows(records)
