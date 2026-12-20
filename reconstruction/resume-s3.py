"""Resumable, bounded ENA transfer to a dedicated S3 prefix. No account identifiers."""
import csv,hashlib,os,time,random,concurrent.futures as cf
import requests,boto3
from pathlib import Path
PART=20_000_000
def parts(n):
    return {i+1:(i*PART,min(n,(i+1)*PART)-1) for i in range((n+PART-1)//PART)}
def validate(rows):
    assert len(rows)==len({r['filename'] for r in rows})==21
    assert sum(int(r['bytes']) for r in rows)==52157851793
    for r in rows:
        assert r['url'].startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/')
        assert r['url'].endswith('/'+r['filename']) and '/' not in r['filename']
def download(r,key,upload,j,bounds):
    a,b=bounds
    for attempt in range(9):
        if time.monotonic()>=end: return None
        try:
            with requests.get(r['url'],headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},timeout=(10,55),stream=True) as response:
                if response.status_code!=206 or response.headers.get('Content-Range')!=f"bytes {a}-{b}/{r['bytes']}":
                    raise ValueError('unexpected response '+str(response.status_code))
                data=bytearray()
                for chunk in response.iter_content(262144):
                    if time.monotonic()>end: return None
                    data.extend(chunk)
                    if len(data)>b-a+1: raise ValueError('oversize')
            if len(data)!=b-a+1:raise ValueError('short range')
            z=s3.upload_part(Bucket=bucket,Key=key,PartNumber=j,UploadId=upload,Body=bytes(data))
            return {'PartNumber':j,'ETag':z['ETag']}
        except (requests.RequestException,ValueError) as exc:
            print(r['filename'],j,str(exc)[:100],flush=True)
            time.sleep(min(50,2**attempt)+random.random())
    return None
def transfer(r):
    key='reads/'+r['filename']
    size=int(r['bytes'])
    seen=s3.list_objects_v2(Bucket=bucket,Prefix=key,MaxKeys=1).get('Contents',[])
    if not any(f['Key']==key for f in seen):
        active=s3.list_multipart_uploads(Bucket=bucket,Prefix=key).get('Uploads',[])
        uid=next((o['UploadId'] for o in active if o['Key']==key),None)
        if uid is None:
            uid=s3.create_multipart_upload(Bucket=bucket,Key=key,ContentType='application/gzip')['UploadId']
        needed=parts(size)
        completed={}
        for page in s3.get_paginator('list_parts').paginate(Bucket=bucket,Key=key,UploadId=uid):
            for item in page.get('Parts',[]):
                j=item['PartNumber']
                if j in needed and item['Size']==needed[j][1]-needed[j][0]+1:
                    completed[j]={'PartNumber':j,'ETag':item['ETag']}
        with cf.ThreadPoolExecutor(max_workers=6) as pool:
            tasks={pool.submit(download,r,key,uid,j,v):j for j,v in needed.items() if j not in completed}
            for task in cf.as_completed(tasks):
                item=task.result()
                if item:completed[tasks[task]]=item
        if set(completed)!=set(needed):return False
        s3.complete_multipart_upload(Bucket=bucket,Key=key,UploadId=uid,MultipartUpload={'Parts':[completed[i] for i in sorted(completed)]})
    obj=s3.get_object(Bucket=bucket,Key=key)
    h=hashlib.md5()
    for chunk in obj['Body'].iter_chunks(8388608):
        h.update(chunk)
    if obj['ContentLength']!=size or h.hexdigest()!=r['md5']:raise ValueError('Stored checksum mismatch '+key)
    print('verified',key,flush=True)
    return True
def main():
    global s3,bucket,end
    s3=boto3.client('s3',region_name='us-east-1')
    bucket=os.environ['BUCKET']
    end=time.monotonic()+39*60
    rows=list(csv.DictReader(open('datasets.tsv'),delimiter='\t'))
    validate(rows)
    done=0
    for r in sorted(rows,key=lambda x:int(x['bytes'])):
        if time.monotonic()>=end:break
        if transfer(r):done+=1
    if done!=len(rows):raise SystemExit('Archive incomplete. Multipart progress retained.')
    s3.put_object(Bucket=bucket,Key='verified.tsv',Body=Path('datasets.tsv').read_bytes())
if __name__=='__main__':main()
