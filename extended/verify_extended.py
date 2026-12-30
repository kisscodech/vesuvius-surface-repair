"""Cross-check per-node values, selected peers and score summaries offline."""
import csv
from pathlib import Path
from collections import Counter, defaultdict
import json
import numpy as np

DIR=Path(__file__).resolve().parent
RESULTS=DIR.parent/'results/extended'


def read(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def verify(root,expected=None):
    selected=json.loads((root/'chosen.json').read_text())
    pairs=read(root/'pairs.csv')
    print('pairs',Counter(r['coverage'] for r in pairs))
    failed=[(r['source'],r['component']) for r in pairs if r['source']==r['target'] and r['primary']!='True']
    if expected:
        assert not failed
    if failed:
        print('Warnings from source self-comparisons',failed,'selected overlap',
              [(r['source'],r['component']) for r in selected if (r['source'],str(r['component'])) in failed])
    assert len({(r['source'],r['component']) for r in selected})==len(selected)
    assert len(selected)==sum(r.get('selected')=='True' for r in pairs)
    if not selected:
        print('No scoreable matches')
        return
    scored=read(root/'score.csv')
    nodes=read(root/'nodes.csv')
    methods=['collar','cli','harmonic','biharmonic','triharmonic']
    by=defaultdict(list)
    for n in nodes:
        by[n['source'],n['component'],n['target']].append(n)
    keys=set()
    subgroups=defaultdict(list)
    for r in scored:
        if r['status']!='scored':
            continue
        key=r['source'],r['component'],r['target']
        assert key not in keys
        keys.add(key)
        subset=by[key]
        assert len(subset)==int(r['nodes'])==len({(v['row'],v['col']) for v in subset})
        for method in methods:
            a=np.asarray([float(n[method+'_vox']) for n in subset])
            assert np.isfinite(a).all() and np.all(a>=0.)
            for stat,value in [('mean',a.mean()),('median',np.median(a)),('p95',np.percentile(a,95))]:
                np.testing.assert_allclose(value,float(r[method+'_'+stat+'_vox']),atol=1.e-10)
        subgroups[r['new_source'],r['primary']].append(r)
    assert keys==set(by)
    if expected:
        assert (len(selected),len(keys),len(nodes))==expected
        per_source=defaultdict(list)
        for r in subgroups['True','True']:
            per_source[r['source']].append(float(r['cli_mean_um'])-float(r['collar_mean_um']))
        print('Strict median paired gain per fresh source',
              {k:round(float(np.median(v)),2) for k,v in per_source.items()})
        assert len(per_source)==5 and all(np.median(v)>0 for v in per_source.values())
    for k,group in subgroups.items():
        masks=len(group)
        matrix=np.array([[float(r[m+'_mean_um']) for m in methods] for r in group])
        flips=np.array([float(r['cli_flipped_mean_vox'])-float(r['collar_flipped_mean_vox']) for r in group])
        differences=matrix[:,1]-matrix[:,0]
        print(k, masks, sum(int(r['nodes']) for r in group), 'medians',np.round(np.median(matrix,axis=0),3),
              'wins',int(sum(differences>0)), 'median gain', round(float(np.median(differences)),3),
              'flipped results',int(sum(np.sign(flips)!=np.sign(differences))))


if __name__=='__main__':
    verify(RESULTS,(26,26,1810))
    if (RESULTS/'second/chosen.json').is_file():
        verify(RESULTS/'second')
