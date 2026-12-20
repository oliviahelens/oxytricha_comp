import concurrent.futures as cf,requests,glob,os,time,csv,sys,hashlib
from pathlib import Path
runs={x['run_accession'][3:]:x for f in glob.glob('PRJNA*') for x in csv.DictReader(open(f),delimiter='\t')}
step=20000000
def fetch(job):
 name,i=job
 a,m=name.split('_'); row=runs[a];url='https://'+row['fastq_ftp'].split(';')[int(m)-1]
 s=i*step;e=min(int(row['fastq_bytes'].split(';')[int(m)-1]),s+step)
 path=Path(f'chunks/{name}.{i:04d}')
 if path.exists() and path.stat().st_size==e-s:return
 for trial in range(20):
  try:
   part=Path(str(path)+'.part'); at=s+(part.stat().st_size if part.exists() else 0)
   t=time.time();r=requests.get(url,headers={'Range':f'bytes={at}-{e-1}'},timeout=55,stream=True)
   assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {at}-{e-1}/'),r.status_code
   with open(str(path)+'.part','ab') as out:
    for b in r.iter_content(65536):
     out.write(b)
     if time.time()-t>180:raise TimeoutError()
   assert os.path.getsize(str(path)+'.part')==e-s
   os.replace(str(path)+'.part',path)
   print(name,i,round(time.time()-t,1),flush=True);return
  except Exception as ex:print('err',name,i,str(ex)[:65],flush=True);time.sleep(8)
if __name__=='__main__':
 jobs=[]
 for opt in sys.argv[2:]:
  n,b,e=opt.split(':');jobs.extend((n,i) for i in range(int(b),int(e)) if i*step<int(runs[n.split('_')[0]]['fastq_bytes'].split(';')[int(n[-1])-1]))
 with cf.ThreadPoolExecutor(int(sys.argv[1])) as pool:list(pool.map(fetch,sorted(jobs,key=lambda t:t[1])))
