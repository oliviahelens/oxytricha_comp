"""Run in AWS CloudShell. One CodeBuild job, private S3 bucket, us-east-1."""
import argparse, base64, json, time, uuid
import boto3

worker = """
import csv,hashlib,os,subprocess,sys
from pathlib import Path
import boto3
s3=boto3.client('s3',region_name='us-east-1')
bucket=os.environ['BUCKET']
rows=list(csv.DictReader(open('datasets.tsv'),delimiter='\\t'))
assert len(rows)==21 and sum(int(x['bytes']) for x in rows)==52157851793
def retrieve(row):
    p=Path(row['filename'])
    key='reads/'+p.name
    if not s3.list_objects_v2(Bucket=bucket,Prefix=key,MaxKeys=1).get('Contents'):
        subprocess.run([sys.executable,'archive.py','.', '--only',p.name],check=True)
        s3.upload_file(str(p),bucket,key,ExtraArgs={'ContentType':'application/gzip'})
        p.unlink()
    obj=s3.get_object(Bucket=bucket, Key=key)
    h=hashlib.md5()
    for b in obj['Body'].iter_chunks(8388608): h.update(b)
    if h.hexdigest()!=row['md5'] or obj['ContentLength']!=int(row['bytes']):
        raise ValueError('Stored object differs from ENA: '+key)
    print('Verified',key,flush=True)
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(max_workers=3) as executor:
    list(executor.map(retrieve,sorted(rows,key=lambda x:int(x['bytes']))))
s3.put_object(Bucket=bucket,Key='verified.tsv',Body=Path('datasets.tsv').read_bytes())
"""
def plan(account,suffix):
    name='oxy-reads-'+suffix
    region='us-east-1'
    bucketarn='arn:aws:s3:::'+name
    trust={'Version':'2012-10-17','Statement':[{'Effect':'Allow','Principal':{'Service':'codebuild.amazonaws.com'},'Action':'sts:AssumeRole','Condition':{'StringEquals':{'aws:SourceAccount':account,'aws:SourceArn':f'arn:aws:codebuild:{region}:{account}:project/{name}'}}}]}
    policy={'Version':'2012-10-17','Statement':[
        {'Effect':'Allow','Action':['s3:ListBucket','s3:GetBucketLocation'],'Resource':bucketarn},
        {'Effect':'Allow','Action':['s3:PutObject','s3:GetObject','s3:AbortMultipartUpload'],'Resource':[bucketarn+'/reads/*',bucketarn+'/verified.tsv']}]}
    commands=['set -eu','cd /tmp','python3 -m pip install -q requests boto3']
    for f,d in [('archive.py','691ce265a337b675f97b5d97ef6dd2d15e2f8f05d4f95f18aa9ffdacea3bc45b'),('datasets.tsv','4ae461cddec5530555ad1b6c28656559c373fb7f5e39816e549db330024498b0')]:
        commands.extend([f'curl -fsSL --retry 5 https://raw.githubusercontent.com/oliviahelens/oxytricha_comp/3e30ee9dd11255069afc0a34601618cde6370ef8/reconstruction/{f} -o {f}',f'echo "{d}  {f}" | sha256sum -c -'])
    commands.append('echo '+base64.b64encode(worker.encode()).decode()+' | base64 -d > import_reads.py')
    commands.append('python3 import_reads.py')
    spec={'version':'0.2','phases':{'build':{'commands':commands}}}
    config=dict(name=name,source={'type':'NO_SOURCE','buildspec':json.dumps(spec)},artifacts={'type':'NO_ARTIFACTS'},
        environment={'type':'LINUX_CONTAINER','image':'aws/codebuild/standard:7.0','computeType':'BUILD_GENERAL1_SMALL','privilegedMode':False,'environmentVariables':[{'name':'BUCKET','value':name}]},
        serviceRole=f'arn:aws:iam::{account}:role/{name}',timeoutInMinutes=720,concurrentBuildLimit=1,
        logsConfig={'cloudWatchLogs':{'status':'DISABLED'},'s3Logs':{'status':'DISABLED'}})
    return name,trust,policy,config

def launch():
    session=boto3.Session(region_name='us-east-1')
    account=session.client('sts').get_caller_identity()['Account']
    name,trust,policy,config=plan(account,uuid.uuid4().hex[:16])
    print('Account',account,'region us-east-1, private bucket and project',name,flush=True)
    print('One 12-hour maximum CodeBuild job plus ongoing S3 storage. No automatic retry.')
    if input('Type IMPORT to start: ').strip()!='IMPORT':return
    s=session.client('s3')
    s.create_bucket(Bucket=name)
    s.put_public_access_block(Bucket=name,PublicAccessBlockConfiguration=dict(BlockPublicAcls=True,IgnorePublicAcls=True,BlockPublicPolicy=True,RestrictPublicBuckets=True))
    s.put_bucket_lifecycle_configuration(Bucket=name,LifecycleConfiguration={'Rules':[{'ID':'abort-incomplete','Status':'Enabled','Filter':{'Prefix':'reads/'},'AbortIncompleteMultipartUpload':{'DaysAfterInitiation':1}}]})
    iam=session.client('iam')
    iam.create_role(RoleName=name,AssumeRolePolicyDocument=json.dumps(trust))
    iam.put_role_policy(RoleName=name,PolicyName='ArchiveOnly',PolicyDocument=json.dumps(policy))
    time.sleep(25)
    cb=session.client('codebuild')
    cb.create_project(**config)
    job=cb.start_build(projectName=name)['build']
    print('Build ID',job['id'])
    print('https://us-east-1.console.aws.amazon.com/s3/buckets/'+name+'?region=us-east-1')
    print('Look for verified.tsv at the bucket root after all checks finish.')
if __name__=='__main__':launch()
