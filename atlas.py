"""Download and check two geometry-only ATLAS shards. No CT downloads."""
from pathlib import Path
import hashlib
import argparse
import sys
import time
from urllib.request import Request, urlopen
from urllib.error import URLError

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
if (HERE.parent / ".cache/atlas-reader").is_dir():
    sys.path.append(str(HERE.parent / ".cache/atlas-reader"))
REV = "fabd0c5496d5584a5f4c5783ee60d471198e182f"
BASE = f"https://huggingface.co/datasets/Qualzz20/ATLAS-15k/resolve/{REV}/data/"
SHARDS = {
    6: (475234784, "cacf6215db185110d69934f36392402c7be37833e151ddb092f40b5e7241e8f3"),
    12: (463985437, "e3bcf7f5e59c148657ab4b38a0ee3ab47b15e23007241ce732707a4f8f61a431"),
}


def verify(path, number):
    size, digest = SHARDS[number]
    with path.open("rb") as f:
        if path.stat().st_size != size or hashlib.file_digest(f, "sha256").hexdigest() != digest:
            raise ValueError(f"{path.name} did not match the publisher's digest")


def shard(number, fetch=False):
    size, _ = SHARDS[number]
    target = DATA / f"train-{number:05d}-of-00018.parquet"
    if not target.exists() and fetch:
        DATA.mkdir(exist_ok=True)
        partial = target.with_suffix(".part")
        for retry in range(4):
            start = partial.stat().st_size if partial.exists() else 0
            if start == size:
                break
            if not 0 <= start < size:
                raise ValueError("Invalid partial download")
            headers = {"Range": f"bytes={start}-{size-1}"} if start else {}
            try:
                with urlopen(Request(BASE + target.name, headers=headers), timeout=60) as r:
                    if start and (r.status != 206 or not r.headers["Content-Range"].startswith(f"bytes {start}-")):
                        raise ValueError("Server cannot resume this download")
                    with partial.open("ab") as f:
                        while buf := r.read(1024**2):
                            if f.tell() + len(buf) > size:
                                raise ValueError("Size exceeds pinned release")
                            f.write(buf)
            except (ConnectionError, TimeoutError, URLError):
                if retry == 3:
                    raise
                time.sleep(2**retry)
        verify(partial, number)
        partial.replace(target)
    verify(target, number)
    return target


def rows(number):
    import numpy as np
    import pyarrow.parquet as pq
    file = pq.ParquetFile(shard(number))
    for batch in file.iter_batches(batch_size=16):
        for i in range(len(batch)):
            meta = {key: batch.column(key)[i].as_py() for key in batch.schema.names if key not in ('x','y','z')}
            if not meta["3DINK_PRIZE_ALLOWED"]:
                continue
            coords = []
            for key in "xyz":
                values = batch.column(key)[i].values
                coords.append(values.flatten().to_numpy().reshape(len(values), -1))
            yield meta, np.stack(coords, axis=-1)


if __name__ == "__main__":
    import pyarrow.parquet as pq
    from collections import Counter
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    for index in SHARDS:
        data = pq.read_table(shard(index, args.fetch), columns=["scroll", "3DINK_PRIZE_ALLOWED"])
        print(index, "verified", Counter(r["scroll"] for r in data.to_pylist() if r["3DINK_PRIZE_ALLOWED"]), flush=True)
