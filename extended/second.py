"""Additional CC BY-NC 4.0 survey on disjoint segment IDs and three other frames."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import collect
import evaluate

LOCK=collect.DIR/'second-inputs.json'
DATA2=collect.DATA/'second'


def inputs(record):
    rows=json.loads(LOCK.read_text())
    for r in rows:
        r['local']=str(DATA2/r['local'])
    return evaluate.inputs(record,rows)


def main(fetch):
    rows=json.loads(LOCK.read_text())
    if fetch:
        collect.DATA=DATA2
        collect.MAX=620000000
        collect.LOCK=LOCK
        collect.fetch()
        rows=json.loads(LOCK.read_text())
    prior=evaluate.inventory(json.loads((collect.DIR/'sources.json').read_text()))
    assert not ({m['id'] for m in rows} & {m['id'] for m in prior})
    for m in rows:
        m['fresh']=True
        m['local']=str(DATA2/m['local'])
    evaluate.RESULTS=collect.RESULTS/'second'
    evaluate.RESULTS.mkdir(exist_ok=True,parents=True)
    chosen=evaluate.screen(rows)
    print(len(chosen),'selected',flush=True)
    evaluate.score(chosen,rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch', action='store_true')
    main(p.parse_args().fetch)
