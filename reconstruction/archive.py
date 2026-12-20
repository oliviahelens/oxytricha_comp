"""Fetch complete FASTQ files from ENA. Requires Python 3.10+ and requests."""
import argparse, csv, hashlib, os, random, shutil, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests

def digest(p):
    h = hashlib.md5()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(2**20), b''):
            h.update(b)
    return h.hexdigest()

def fetch(r):
    out = args.directory / r['filename']
    tmp = out.with_suffix('.gz.part')
    n = int(r['bytes'])
    if not out.exists() and not args.verify:
        failures = 0
        while (start := tmp.stat().st_size if tmp.exists() else 0) < n:
            stop = min(n, start + 20_000_000)
            try:
                with requests.get(r['url'], headers={'Range': f'bytes={start}-{stop-1}', 'Accept-Encoding':'identity'}, stream=True, timeout=(30,100)) as response:
                    response.raise_for_status()
                    if response.status_code == 206:
                        if response.headers.get('Content-Range') != f'bytes {start}-{stop-1}/{n}':
                            raise ValueError('Unexpected byte range')
                    elif response.status_code == 200 and start == 0:
                        stop = n
                    else:
                        raise ValueError('Server did not honor resume request')
                    with tmp.open('ab') as f:
                        for b in response.iter_content(131072):
                            if f.tell()+len(b)>stop:
                                raise ValueError('Unexpected response length')
                            f.write(b)
                        if f.tell()!=stop:
                            raise ValueError('Short response')
                failures=0
                print(out.name,stop,n,flush=True)
            except (requests.RequestException,ValueError) as ex:
                failures += 1
                print(out.name, str(ex)[:100], flush=True)
                if failures >= 15:
                    return False
                time.sleep(min(120,2**failures)+random.random()*3)
    src = out if out.exists() or args.verify else tmp
    if not src.exists() or src.stat().st_size!=n or digest(src)!=r['md5']:
        print('Missing or corrupt:',src,flush=True)
        return False
    if src!=out:
        os.replace(tmp,out)
    print('Verified',out,flush=True)
    return True

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--only',nargs='+',help='Run IDs, sample groups MIC/MAC/RNA, or filenames')
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--verify',action='store_true')
    args=p.parse_args()
    rows=list(csv.DictReader(Path(__file__).with_name('datasets.tsv').open(),delimiter='\t'))
    if args.only:
        labels=lambda r:{r['run'],r['sample'],r['filename']}
        unknown=set(args.only)-set().union(*map(labels,rows))
        if unknown: p.error(f'Unknown selection {unknown}')
        rows=[r for r in rows if labels(r).intersection(args.only)]
    args.directory.mkdir(parents=True,exist_ok=True)
    needed=0
    for r in rows:
        f=args.directory/r['filename']
        tmp=f.with_suffix('.gz.part')
        if not f.exists():
            needed+=max(0,int(r['bytes'])-(tmp.stat().st_size if tmp.exists() else 0))
    print(len(rows),'files, remaining bytes',needed,flush=True)
    if not args.verify and shutil.disk_usage(args.directory).free<needed+500_000_000:
        p.error('Insufficient space. Choose a larger destination or use --only.')
    with ThreadPoolExecutor(args.workers) as pool:
        results=list(pool.map(fetch,rows))
    print(sum(results),'of',len(rows),'verified')
    raise SystemExit(0 if all(results) else 1)
