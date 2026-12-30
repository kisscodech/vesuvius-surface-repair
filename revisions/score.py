"""Compare one target per genuine gap, using observable rim agreement only."""
import csv
import json
from pathlib import Path
from collections import defaultdict
import numpy as np

HERE=Path(__file__).resolve().parent


def choose(rows):
    eligible=defaultdict(list)
    for r in rows:
        if r['coverage'] in ('continuous','projection on crop boundary'):
            eligible[(r['source'],int(r['component']))].append(r)
    def rank(r):
        primary=r['primary']=='True'
        n=r['same_normal_2' if primary else 'same_normal_4']
        return (not primary,-int(n),float(r['median_vox']),r['target'])
    return [min(pool,key=rank) for _,pool in sorted(eligible.items())]


def compare(rows):
    get=lambda k: np.asarray([float(r[k]) for r in rows])
    b=get('cli_mean_um')
    a=get('collar_mean_um')
    result=dict(gaps=len(rows),source_meshes=len(set(r['source'] for r in rows)),
                target_meshes=len(set(r['target'] for r in rows)),nodes=int(get('nodes').sum()),
                median_paired_gain_um=float(np.median(b-a)),mean_paired_gain_um=float(np.mean(b-a)),
                cli_wins=int((b<a).sum()),collar_wins=int((a<b).sum()))
    for method in ['cli','collar','harmonic','biharmonic','triharmonic']:
        z=get(method+'_mean_um')
        delta=get(method+'_flipped_mean_vox')-get('collar_flipped_mean_vox')
        result[method]=dict(median_um=float(np.median(z)),p95_um=float(np.percentile(z,95)),
                            collar_wins=int((a<z).sum()),ties=int((a==z).sum()),
                            flipped_collar_wins=int((delta>0).sum()))
    return result


def summarize():
    with (HERE/'cross-matches.csv').open() as f:
        rows=list(csv.DictReader(f))
    picked=choose(rows)
    with (HERE/'selected.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(picked)
    if 'cli_mean_um' not in rows[0]:
        print(len(picked),'selected, scoring in progress')
        return
    series=choose([r for r in rows if r['source_series']!=r['target_series']])
    out={}
    for name,group in [('strict',[r for r in picked if r['primary']=='True']),
                       ('relaxed_only',[r for r in picked if r['primary']=='False']),
                       ('cross_series',series)]:
        valid=[r for r in group if r['coverage']=='continuous']
        out[name]=dict(eligible=len(group),boundary_exclusions=len(group)-len(valid),
                       stats=compare(valid) if valid else None)
        print(name,out[name])
    (HERE/'scores.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    summarize()
