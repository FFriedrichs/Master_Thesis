from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path
from time import monotonic, sleep
from urllib.request import Request, urlopen

from stream_unzip import stream_unzip

URL = 'https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip'
SIZE = 15760443389
BLOCK = 16 * 1024 * 1024
OUTPUT = Path('/workspace/work/N-CMAPSS_DS05.h5')

def fetch(start):
    end = min(start + BLOCK, SIZE) - 1
    for attempt in range(4):
        try:
            with urlopen(Request(URL, headers={'Range': f'bytes={start}-{end}'}), timeout=35) as r:
                if r.status != 206 or r.headers.get('Content-Range') != f'bytes {start}-{end}/{SIZE}':
                    raise ValueError(f'Unexpected range response {r.status}, {r.headers.get("Content-Range")}')
                b = r.read()
                if len(b) != end - start + 1:
                    raise ValueError(f'Truncated range {start}, received {len(b)}')
                return b
        except Exception:
            if attempt == 3:
                raise
            sleep(attempt + 1)

def source():
    starts = iter(range(0, SIZE, BLOCK))
    began = monotonic()
    with ThreadPoolExecutor(max_workers=8) as pool:
        waiting = [pool.submit(fetch, start) for start in islice(starts, 8)]
        i = 0
        while waiting:
            data = waiting.pop(0).result()
            start = next(starts, None)
            if start is not None:
                waiting.append(pool.submit(fetch, start))
            if i % 32 == 0:
                print(f'Fetched {i * BLOCK / 1e9:.2f} GB after {monotonic() - began:.0f}s', flush=True)
            i += 1
            yield data

for outer_name, _, outer in stream_unzip(source()):
    if outer_name.endswith(b'/data_set.zip'):
        for name, size, chunks in stream_unzip(outer):
            print('Inner member:', name.decode(), size, flush=True)
            if name.endswith(b'/N-CMAPSS_DS05.h5'):
                partial = OUTPUT.with_suffix('.partial')
                with partial.open('wb') as file:
                    for chunk in chunks:
                        file.write(chunk)
                partial.rename(OUTPUT)
                print('Extracted DS05', OUTPUT.stat().st_size, flush=True)
                raise SystemExit
            for _ in chunks:
                pass
    else:
        for _ in outer:
            pass
raise ValueError('DS05 missing')
