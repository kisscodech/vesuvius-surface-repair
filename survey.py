"""Recreate the 32-mesh survey from a URL and hash lock without needing the live catalog."""
import json
import argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import more
from native import BASE, FILES


def survey(fetch):
    planned=json.loads((more.HERE/'survey-inputs.json').read_text())
    assert planned['catalog_sha256']==more.CAT_HASH
    budget=more.Budget()
    with ThreadPoolExecutor(4) as pool:
        for m in planned['records']:
            if not m['mesh'].startswith(BASE) or Path(m['local']).name!=m['local'] or '..' in m['local']:
                raise ValueError('Unexpected survey input')
            if fetch:
                hashes=dict(zip(FILES,pool.map(lambda f:budget.receive(m,f),FILES)))
                if hashes!=m['sha256']:
                    raise ValueError(m['local'])
            m.update(more.analyze(m))
    if not more.MANIFEST.exists():
        more.MANIFEST.write_text(json.dumps(planned,indent=2)+'\n',encoding='utf8')
    records=more.verify()
    if [m['sha256'] for m in records]!=[m['sha256'] for m in planned['records']]:
        raise ValueError("Survey inputs differ")
    print(len(records),'meshes',sum(len(m['passed']) for m in records),'geometric proposals')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fetch',action='store_true')
    survey(p.parse_args().fetch)
