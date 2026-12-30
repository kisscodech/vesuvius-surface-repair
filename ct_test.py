"""Repeat the extended matching study with the fixed CT refinement and all-node audit."""
import argparse
import json
import csv
from urllib.error import HTTPError
from extended import evaluate as E
from audit.fullspan import node_check
from ct_data import CACHE,HERE,ensure,estimate,DEV
from guided import refine
from overlap import distance_to_patch
import numpy as np

OUT=HERE/'results/extended'


def key(r):
    return r['source'],int(r['component']),r['target']


def measure(r,allow):
    group,sid,cid=r['group'],r['source'],r['component']
    grid,mask,ref,um=E.inputs(r)
    grid[mask]=estimate(grid,mask)[0].astype('f4')
    root=ensure(group,grid,mask,f'test-{sid}-{cid}',allow)
    fit,stat=refine(grid,mask,root)
    check=node_check(fit,mask,root,True)
    status=stat['status'] if stat['status']!='inspect' else check['status']
    result=dict(status=status,**{k:v for k,v in stat.items() if k!='status'},
                xy_covered=check['covered'],xy_reliable=check['reliable'],
                xy_deg=check['degrees'],xy_conflict=check['conflict_pct'])
    for label,p in [('ct',fit),('original',grid)]:
        result[label+'_um']=float(distance_to_patch(p[mask],ref).mean()*um)
        result[label+'_reverse_um']=float(distance_to_patch(p[mask],ref[:,::-1]).mean()*um)
    return result


def run(allow):
    rows=json.loads((OUT/'chosen.json').read_text())
    table=[]
    for r in sorted(rows,key=lambda r:(not r['primary'],r['source'],r['component'])):
        if (r['group'],r['source'],r['component']) in DEV:continue
        entry={k:r[k] for k in ('group','source','component','target','nodes','primary','new_source')}
        try:
            entry.update(measure(r,allow))
        except HTTPError as e:
            if e.code!=404:raise
            entry.update(status='hold, missing CT')
        except FileNotFoundError:
            if allow:raise
            entry.update(status='hold, missing CT')
        table.append(entry)
        E.savecsv(OUT/'guided.partial',table)
    (OUT/'guided.partial').replace(OUT/'guided.csv')
    print(len(table),'evaluations',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    run(p.parse_args().fetch)
