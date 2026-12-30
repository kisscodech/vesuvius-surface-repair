"""Compare per-node CT checks with previous center sections. Run as python -m audit.recheck."""
from pathlib import Path
import argparse
import csv
import numpy as np
from scipy import ndimage as ndi

import more
import repair
import sections
import villa_cli
from .fullspan import node_check

HERE = Path(__file__).resolve().parent
NATURAL = [
    ('PHerc0009B', '20250919064353', 15),
    ('PHerc0814', '20250925161630', 4),
    ('PHerc0814', '20250926051122', 38),
]
TOP_UP = {'PHerc0814': (27,20,16),'PHerc0841':(119,19,18),'PHerc1447':(170,24,39)}


def check_extra(fetch):
    """Read three edge tiles needed to give both algorithms the same CT availability."""
    old = sections.VOLUMES.get('PHerc0814')
    sections.VOLUMES['PHerc0814']='20250804134230-9.362um-1.2m-113keV'
    previous = sections.RESULTS
    sections.RESULTS = HERE
    try:
        for group,key in TOP_UP.items():
            sections.fetch(group,{key},fetch,suffix='-audit')
    finally:
        sections.RESULTS = previous
        if old is None:
            sections.VOLUMES.pop('PHerc0814')
        else:
            sections.VOLUMES['PHerc0814'] = old


def cases():
    for group in ('PHerc0343','PHerc0211','PHerc0841'):
        ref,hole,vc,ours,tag=sections.example(group)
        yield group,tag,hole,{'reference':ref,'Villa':vc,'collar':ours}
    for index in (3,5,6,7,11):
        ref,hole,vc,ours,tag=sections.example('PHerc1447',index)
        yield 'PHerc1447',tag,hole,{'Villa':vc,'collar':ours}
    for group,segment,index in NATURAL:
        mesh=repair.load(more.DATA/(group+'-'+segment+'.tifxyz'))
        labels,_=ndi.label(~repair.valid(mesh),np.ones((3,3)))
        a,b=ndi.find_objects(labels)[index-1]
        sl=np.s_[a.start-5:a.stop+5,b.start-5:b.stop+5]
        hole=labels[sl]==index
        source=mesh[sl].astype(float)
        source[hole]=np.nan
        vc,_=villa_cli.native_fill(source,hole)
        ours=source.copy()
        ours[hole]=repair.estimate(source,hole)[0].astype('f4')
        yield group,'actual gap '+str(index),hole,{'Villa':vc,'collar':ours}


def run():
    # Keep ephemeral CLI files next to this script, separate from the source mesh.
    previous = villa_cli.HERE
    villa_cli.HERE = HERE
    rows=[]
    try:
        for group,tag,hole,methods in cases():
            for method,mesh in methods.items():
                result=node_check(mesh,hole,sections.DATA/group,tiles=True)
                points=mesh[hole].astype(float)
                center=int(round(points[:,2].mean()))
                count=int(np.sum(np.abs(points[:,2]-center)<=40))
                z_min,z_max=[result.pop(k)[2] for k in ('xyz_min','xyz_max')]
                entry=dict(group=group,tag=tag,method=method,z_min=z_min,z_max=z_max,
                           in_own_center_slab=count,**result)
                rows.append(entry)
    finally:
        villa_cli.HERE=previous
    assert len(rows)==25
    with (HERE/'fullspan.csv').open('w',newline='',encoding='utf8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(r['group'],r['tag'],r['method'],r['n'],r['covered'],r['reliable'],
              r['conflicts'],r['status'])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true')
    check_extra(parser.parse_args().fetch)
    run()
