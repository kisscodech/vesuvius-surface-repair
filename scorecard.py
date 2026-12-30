"""Match rows by experiment keys, check the pinned converter, regenerate the report."""
import csv
import json
import numpy as np
from benchmark import HERE, RESULTS
from villa_cli import SHA256

LABELS={'collar':'Collar','cli':'Villa executable','harmonic':'Harmonic','biharmonic':'Biharmonic',
        'triharmonic':'Triharmonic','villa':'Villa objective in SciPy'}
SPLITS={'test':'Held-out ATLAS surfaces','native':'Original tifxyz spacing','shapes':'Transferred gap outlines'}


def table(name):
    with (RESULTS/(name+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def matched(split):
    rows=table(split)
    if split=='shapes':
        assert len(rows)==50 and all(float(r['cli_known_f32_max'])==0 for r in rows)
        return rows
    key=lambda r:tuple(r[k] for k in ('id','group','row','col','radius','nodes','um_per_voxel'))
    official=table('cli-'+split)
    by_key={key(r):r for r in official}
    assert len(rows)==len(by_key)==len(official)==dict(test=216,native=98)[split]
    for r in rows:
        b=by_key.pop(key(r))
        assert b['exe_sha256']==SHA256 and b['nodes']==b['filled']
        assert float(b['known_f32_max'])==float(b['known_input_max'])==0
        r.update(b)
    assert not by_key
    return rows


def score(rows, method='cli'):
    col=lambda k:np.asarray([float(r[k]) for r in rows])
    a,b=col('collar_normal'),col(method+'_normal')
    assert np.isfinite(a+b).all()
    return dict(n=len(rows),baseline=float(np.median(b)),candidate=float(np.median(a)),
                gain=float(np.median(b-a)),vox=float(np.median((b-a)/col('um_per_voxel'))),
                wins=int(np.sum(a<b)),ties=int(np.sum(a==b)),p95=float(np.percentile(b,95)),
                xyz=float(np.median(col(method+'_xyz'))),
                rejected=sum(r[method+'_safe']!='passed' for r in rows))


def main():
    lines=['# Surface recovery results','',
           'Each row in the source tables represents one masked region. Each region has equal weight. '
           'Errors are in micrometers. Normal error is the mean absolute displacement along the local normal of the hidden reference mesh. '
           'The 95th percentile is over region means. Wins and ties compare those means. '
           'The paired gain is the median of within-region differences, positive when collar is better. '
           'The geometry screen is shown separately. Raw rows include rejected solutions.',
           '', 'The official comparator is the pinned Windows executable, including its own optimization and stopping rules. '
           'The SciPy approximation is a sensitivity check only. A mask can cover multiple nodes on the same sheet. '
           'Scroll inventories overlap between experiments and repeated observations are correlated. Do not pool counts for significance testing.']
    summary={}
    for name,title in SPLITS.items():
        rows=matched(name)
        full=score(rows)
        accepted=[r for r in rows if r['collar_safe']=='passed']
        clean=score(accepted)
        summary[name]=dict(all=full,accepted=clean)
        lines+=['',f'## {title}','',
                f"{len(rows)} masks, {sum(int(r['nodes']) for r in rows):,} hidden nodes. "
                f"Median paired gain against the executable was {full['gain']:.3f} µm ({full['vox']:.3f} voxel at each scan’s spacing). "
                f"The SciPy solver reported convergence for {sum(r['vc_converged']=='True' for r in rows)} masks.",'',
                '| Method | Median normal | p95 normal | Median XYZ | Collar wins | Ties | Flagged |',
                '|---|---:|---:|---:|---:|---:|---:|']
        for m,label in LABELS.items():
            x=score(rows,m)
            wt='— | —' if m=='collar' else f"{x['wins']} | {x['ties']}"
            lines.append(f"| {label} | {x['baseline']:.3f} | {x['p95']:.3f} | {x['xyz']:.3f} | {wt} | {x['rejected']} |")
        lines+=['',f"On the {len(accepted)} proposals passing the collar geometry checks, median normal error was "
                f"{clean['candidate']:.3f} µm for collar versus {clean['baseline']:.3f} µm for Villa on the same masks. "
                f"Collar won {clean['wins']} of these.",'',
                '| Inventory or size | Masks | Villa median | Collar median | Paired gain | Wins |',
                '|---|---:|---:|---:|---:|---:|']
        for k in (['group'] if name=='shapes' else ['group','radius']):
            for key in sorted({r[k] for r in rows},key=int if k=='radius' else str):
                cell=score([r for r in rows if r[k]==key])
                label=key if k=='group' else 'Radius '+key
                lines.append(f"| {label} | {cell['n']} | {cell['baseline']:.3f} | {cell['candidate']:.3f} | {cell['gain']:.3f} | {cell['wins']} |")
        worst=max(rows,key=lambda r:float(r['collar_normal'])-float(r['cli_normal']))
        lines+=['',f"Largest regression by mean normal error was {worst['id']} at row {worst['row']}, column {worst['col']}. "
                f"Collar gave {float(worst['collar_normal']):.2f} µm and Villa {float(worst['cli_normal']):.2f} µm. "
                f"The collar geometry screen returned “{worst['collar_safe']}”.",
                '',f'[Per-mask values](results/{name}.csv)'+('' if name=='shapes' else f' · [Converter values](results/cli-{name}.csv)')]
    (HERE/'RESULTS.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
    (RESULTS/'summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    (HERE/'private').mkdir(exist_ok=True)
    (HERE/'private/numbers.js').write_text('const scores='+json.dumps(summary)+';\n',encoding='utf8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
