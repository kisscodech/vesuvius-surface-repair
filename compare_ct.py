"""Join by source, gap and peer. Never interpret rows as independent replicates."""
import csv
import json
from pathlib import Path
import numpy as np

DIR=Path(__file__).resolve().parent/'results/extended'


def read(name):
    with (DIR/name).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def key(row):
    return row['group'],row['source'],int(row['component']),row['target']


def analyze():
    guided=read('guided.csv')
    old=read('score.csv')
    src={key(k):k for k in old}
    assert len(guided)==len(src)==len(old)==26 and len(set(map(key,guided)))==26
    for k in guided:
        peer=src[key(k)]
        assert all(peer[f]==k[f] for f in ['primary','new_source','nodes'])
        if not k['ct_um']:
            assert k['status']=='hold, missing CT'
            continue
        assert np.isclose(float(k['original_um']),float(peer['collar_mean_um']),rtol=1.e-7)
        for m in ['cli','collar','biharmonic','triharmonic','harmonic']:
            k[m+'_um']=peer[m+'_mean_um']
        k['flipped_cli_um']=float(peer['cli_flipped_mean_vox'])*float(peer['cli_mean_um'])/float(peer['cli_mean_vox'])
    summary={}
    for new in ['True','False']:
        for strict in ['True','False']:
            label=('new' if new=='True' else 'previous')+('-strict' if strict=='True' else '-relaxed')
            group=[k for k in guided if k['new_source']==new and k['primary']==strict]
            usable=[k for k in group if k['ct_um']]
            subset=[k for k in usable if k['status']=='inspect']
            info=dict(cases=len(group),with_ct=len(usable),inspect=len(subset),
                      nodes=sum(int(r['nodes']) for r in usable),
                      proposed_nodes=sum(int(r['nodes']) for r in subset))
            for name,rows in [('all',usable),('screened',subset)]:
                if not rows:continue
                def col(k):return np.array([float(r[k]) for r in rows])
                a=col('ct_um')
                methods={}
                for method in ['cli','harmonic','biharmonic','triharmonic','collar','ct']:
                    b=col(method+'_um')
                    methods[method]=dict(median=float(np.median(b)),ct_closer=int((a<b).sum()),
                                         ties=int((a==b).sum()),median_paired_gain=float(np.median(b-a)))
                methods['opposite_diagonal_wins_vs_cli']=int((col('ct_reverse_um')<col('flipped_cli_um')).sum())
                info[name]=methods
            summary[label]=info
            print(label,len(usable),len(subset),info['proposed_nodes'],
                  [(m,round(info['all'][m]['median'],3),info['all'][m]['ct_closer']) for m in ('cli','collar','triharmonic','ct')])
    (DIR/'comparison.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    return summary


if __name__=='__main__':
    analyze()
