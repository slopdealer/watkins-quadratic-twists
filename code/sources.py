"""Get only the needed files, reusing the earlier manifest read-only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from urllib.request import urlopen

import os

CODE = Path(__file__).resolve().parent
HERE = CODE.parent / 'data'
OLD = HERE
CACHE = Path(os.environ.get('WATKINS_CACHE', CODE.parent / '.cache'))
def manifest():
    return json.loads((OLD/'source_manifest.json').read_text())['files']


def get(item):
    name = item['name']
    CACHE.mkdir(parents=True,exist_ok=True)
    target = CACHE/name
    if target.exists():
        assert sha256(target.read_bytes()).hexdigest() == item['sha256']
    else:
        for attempt in range(3):
            try:
                with urlopen(item['url'], timeout=25) as r:
                    b = r.read()
                assert sha256(b).hexdigest() == item['sha256']
                temp = target.with_suffix(target.suffix+'.tmp')
                temp.write_bytes(b)
                temp.replace(target)
                break
            except Exception:
                if attempt == 2:
                    raise
    return target


def inputs(both=False):
    wanted = [f for f in manifest() if f['name'].startswith('allcurves') or
              (both and int(f['name'].split('.')[1].split('-')[0]) < 50000)]
    with ThreadPoolExecutor(5) as pool:
        yield from pool.map(get, wanted)


if __name__ == '__main__':
    for file in inputs(True):
        print(file.name, flush=True)
