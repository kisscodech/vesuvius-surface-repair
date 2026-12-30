"""Prepare an optional selection TIFF using local raw CT blocks in the same scan frame."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
import tifffile
from repair import proposals, load, export
from collar import valid
from inspection import tissue_angle, conflicts, plane_at
from sections import slices
from triage import verdict


def neighborhood(root, x, y, z, tiles):
    root=Path(root)
    if not tiles:
        spec=json.loads((root/'.zarray').read_text())
        if not (spec['chunks']==[128]*3 and spec['dtype']=='|u1' and spec['order']=='C'
                and spec['compressor'] is None and not spec.get('filters')
                and spec.get('dimension_separator')=='/'):
            raise ValueError("Expected uncompressed uint8 Zarr v2 in 128 cubed Z/Y/X chunks, slash paths")
    blocks={}
    for iz in range((z-40)//128,(z+40)//128+1):
        for iy in range((y-146)//128,(y+146)//128+1):
            for ix in range((x-146)//128,(x+146)//128+1):
                file=root/f'{iz}_{iy}_{ix}.bin' if tiles else root/str(iz)/str(iy)/str(ix)
                if file.is_file():
                    if file.stat().st_size!=128**3:
                        raise ValueError("Wrong CT chunk size")
                    blocks[iz,iy,ix]=np.memmap(file,dtype=np.uint8,mode='r',shape=(128,128,128))
    return blocks


def assess(mesh, hole, root, tiles):
    x,y,z=map(int,mesh[hole].astype(float).mean(0).round())
    blocks=neighborhood(root,x,y,z,tiles)
    errors=[]
    planes=[]
    for k in range(z-40,z+41,4):
        image=plane_at(blocks,x,y,k,146)
        if image is None:
            continue
        lines=np.array(slices(mesh.astype(float),hole,k)).reshape(-1,2,2)-[x-146,y-146]
        values=conflicts(lines,*tissue_angle(image))
        if values:
            errors.extend(values)
            planes.append(k)
    stats=dict(n=len(errors),degrees=float(np.median(errors)) if errors else None,
               conflict_pct=float(100*np.mean(np.array(errors)>30)) if errors else None)
    status=verdict(dict(frames=planes,stats={'Collar':stats}),'Collar')
    return dict(status=status,center_xyz=[x,y,z],sections=planes,**stats)


def screen(source,root,destination,tiles=False):
    source, root, destination=map(lambda p:Path(p).resolve(),[source,root,destination])
    if not root.is_dir() or destination.exists() or any(p in destination.parents for p in [source,root]):
        raise ValueError("Choose an existing scan and a new separate review directory")
    grid=load(source)
    out,edits,notes=proposals(grid)
    labels,_=ndi.label(~valid(grid),np.ones((3,3)))
    selection=np.zeros_like(edits)
    results=[]
    for item in notes:
        if item['status']!='passed':
            continue
        y,x,yy,xx=item['bounds_rc']
        box=np.s_[y-5:yy+5,x-5:xx+5]
        mask=labels[box]==item['component']
        r=assess(out[box],mask,root,tiles)
        results.append(dict(component=item['component'],size=item['size'],**r))
        if r['status']=='inspect':
            selection[box][mask]=1
    destination.mkdir(parents=True)
    (destination/'checks.json').write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
    target=destination/'selection.tif'
    tifffile.imwrite(target,selection,metadata=None)
    if selection.any():
        export(source,destination/'provisional',target)
    print(int(selection.sum()),'nodes for review. Direction checks cannot verify sheet identity.')
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('scan',type=Path,help='Matching local Zarr level 0 or a cache directory with --tiles')
    p.add_argument('destination',type=Path)
    p.add_argument('--tiles',action='store_true',help='Use cached z_y_x.bin blocks')
    opts=p.parse_args()
    screen(opts.source, opts.scan, opts.destination, opts.tiles)
