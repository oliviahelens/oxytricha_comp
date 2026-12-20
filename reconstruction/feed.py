import sys,zlib,gzip,os,time,hashlib
from pathlib import Path
from dl import runs,step
name=sys.argv[1];n=int(sys.argv[2]);full=name.startswith('1013484')
p=Path('chunks'); z=zlib.decompressobj(31);buf=b'';digest=hashlib.sha256();reads=0;bp=0;first=b'';last=b''
for i in range(n):
 f=p/f'{name}.{i:04d}'
 while not f.exists():time.sleep(4)
 b=f.read_bytes();digest.update(b)
 while b:
  if z.eof:z=zlib.decompressobj(31)
  raw=z.decompress(b);b=z.unused_data
  lines=(buf+raw).split(b'\n')
  k=(len(lines)-1)//4*4;buf=b'\n'.join(lines[k:])
  if not k:continue
  assert lines[0].startswith(b'@SRR') and lines[k-2].startswith(b'+')
  first=first or lines[0];last=lines[k-4];reads+=k//4;bp+=sum(map(len,lines[1:k:4]))
  sys.stdout.buffer.write(b'\n'.join(lines[:k])+b'\n')
with open(name+'.stats','w') as f:print(name,n,reads,bp,digest.hexdigest(),first,last,file=f)
