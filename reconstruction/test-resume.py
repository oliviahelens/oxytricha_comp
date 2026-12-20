"""Offline test with missing, already-stored, and corrupt parts."""
import importlib.util,hashlib,time,unittest.mock as mock,csv
spec=importlib.util.spec_from_file_location('transfer','resume-s3.py')
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
m.validate(list(csv.DictReader(open('datasets.tsv'),delimiter='\t')))
class Fake:
    def __init__(self):
        self.data={1:b'ACGT',3:b'no'}
        self.full=None
    def list_objects_v2(self,**kw):
        return {'Contents':[{'Key':kw['Prefix']}] if self.full else []}
    def list_multipart_uploads(self,**kw):return {'Uploads':[dict(Key=kw['Prefix'],UploadId='id')]}
    def get_paginator(self,name):return self
    def paginate(self,**kw):
        for i,b in self.data.items():yield {'Parts':[dict(PartNumber=i,ETag=str(i),Size=len(b))]}
    def upload_part(self,PartNumber,Body,**kw):
        self.data[PartNumber]=Body
        return {'ETag':str(PartNumber)}
    def complete_multipart_upload(self,MultipartUpload,**kw):
        self.full=b''.join(self.data[p['PartNumber']] for p in MultipartUpload['Parts'])
    def get_object(self,**kw):return {'ContentLength':len(self.full),'Body':self}
    def iter_chunks(self,n):return [self.full]
class Response:
    status_code=206
    def __init__(self,url,headers,**kw):
        self.a,self.b=map(int,headers['Range'][6:].split('-'))
        assert self.a>=4
        self.headers={'Content-Range':f'bytes {self.a}-{self.b}/{len(test)}'}
    def __enter__(self):return self
    def __exit__(self,*args):pass
    def iter_content(self,n):yield test[self.a:self.b+1]
test=b'ACGTGATCTGA'
m.s3=Fake();m.bucket='test';m.PART=4;m.end=time.monotonic()-1
r=dict(filename='test',bytes=str(len(test)),md5=hashlib.md5(test).hexdigest(),url='sample')
assert not m.transfer(r)
m.end=time.monotonic()+60
with mock.patch.object(m.requests,'get',Response):
    assert m.transfer(r)
    assert m.s3.full==test
    assert m.transfer(r)
    m.s3.full=b'corrupt'
    try:m.transfer(r)
    except ValueError:pass
    else:raise AssertionError('Corrupt file passed')
