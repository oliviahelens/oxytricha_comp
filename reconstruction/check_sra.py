import concurrent.futures as cf,csv,requests
def check(a):
 url=f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{a}/{a}'
 try:
  r=requests.get(url,headers={'Range':'bytes=0-15'},stream=True,timeout=22)
  with r:
   data=next(r.iter_content(16))
   if r.status_code==206 and data.startswith(b'NCBI.sra'):return a,r.headers['Content-Range'].split('/')[-1],r.headers.get('ETag','').strip('"'),'s3://sra-pub-run-odp/sra/'+a+'/'+a
   print(a,r.status_code,data)
 except Exception as e:print(a,str(e)[:80])
runs=sorted({r['run'] for r in csv.DictReader(open('datasets.tsv'),delimiter='\t')})
with cf.ThreadPoolExecutor(4) as p:
 rows=list(filter(None,p.map(check,runs)))
 print(len(rows),sum(int(x[1]) for x in rows))
 with open('sra-aws.tsv','w') as f:
  print('run','bytes','etag','url',sep='\t',file=f)
  for row in rows:print(*row,sep='\t',file=f)
