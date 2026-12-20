#!/usr/bin/env bash
# Run in Google Cloud Shell with a dedicated billing-enabled project.
# Usage: bash cloud-import.sh PROJECT_ID [--resume]
set -euo pipefail
project=${1:?Specify the target Google Cloud project ID}
[[ "$project" =~ ^[a-z][a-z0-9-]{4,28}[a-z0-9]$ ]] || exit 2
export CLOUDSDK_CORE_PROJECT="$project"
number=$(gcloud projects describe "$project" --format='value(projectNumber)')
[[ "$number" =~ ^[0-9]+$ ]] || exit 2
bucket="oxytricha-${number}-reads"
sa="oxy-import@$project.iam.gserviceaccount.com"
worker=$(mktemp)
trap 'rm -f "$worker"' EXIT
if [[ ${2:-} != --resume ]]; then
  gcloud services enable compute.googleapis.com storage.googleapis.com iam.googleapis.com
  gcloud storage buckets create "gs://$bucket" --location=us-central1 --default-storage-class=STANDARD --uniform-bucket-level-access --public-access-prevention
  gcloud iam service-accounts create oxy-import --display-name='Oxytricha archive importer'
  sleep 20
fi
for role in objectCreator objectViewer; do
  gcloud storage buckets add-iam-policy-binding "gs://$bucket" --member="serviceAccount:$sa" --role="roles/storage.$role"
done
cat >"$worker" <<'WORKER'
#!/usr/bin/env bash
set -euo pipefail
export DEBIAN_FRONTEND=noninteractive
apt-get -o Acquire::Retries=4 update
apt-get -o Acquire::Retries=4 install -y python3-venv curl
mkdir -p /var/lib/oxy-import
cd /var/lib/oxy-import
python3 -m venv env
env/bin/pip install requests google-cloud-storage
for f in datasets.tsv archive.py; do
 curl -fsSL --retry 5 "https://raw.githubusercontent.com/oliviahelens/oxytricha_comp/3e30ee9dd11255069afc0a34601618cde6370ef8/reconstruction/$f" -o "$f"
done
sha256sum -c <<'HASH'
691ce265a337b675f97b5d97ef6dd2d15e2f8f05d4f95f18aa9ffdacea3bc45b  archive.py
4ae461cddec5530555ad1b6c28656559c373fb7f5e39816e549db330024498b0  datasets.tsv
HASH
env/bin/python -u - <<'PY'
import base64,csv,sys,subprocess
from pathlib import Path
from google.cloud import storage
bucket=storage.Client().bucket("BUCKET_NAME")
rows=list(csv.DictReader(open('datasets.tsv'),delimiter='\t'))
assert len(rows)==21 and sum(int(r['bytes']) for r in rows)==52157851793
def ok(obj,r):
    return obj and obj.size==int(r['bytes']) and obj.md5_hash==base64.b64encode(bytes.fromhex(r['md5'])).decode()
def transfer(r):
    p=Path(r['filename'])
    key='reads/'+p.name
    found=bucket.get_blob(key)
    if found:
        if not ok(found,r): raise RuntimeError('Unexpected existing object '+key)
        return
    subprocess.run([sys.executable,'archive.py','.', '--only',p.name],check=True)
    blob=bucket.blob(key,chunk_size=8388608)
    blob.upload_from_filename(str(p),content_type='application/gzip',if_generation_match=0,checksum='md5',timeout=300)
    if not ok(bucket.get_blob(key),r): raise RuntimeError('Unverified object '+key)
    print('Verified in bucket',key)
    p.unlink()
for r in sorted(rows,key=lambda row:int(row['bytes'])):
    transfer(r)
if all(ok(bucket.get_blob('reads/'+r['filename']),r) for r in rows):
    if not bucket.get_blob('verified.tsv'):
        bucket.blob('verified.tsv').upload_from_filename('datasets.tsv',if_generation_match=0)
    print('All 21 objects verified')
else:
    raise RuntimeError('Incomplete archive')
PY
WORKER
sed -i "s/BUCKET_NAME/$bucket/g" "$worker"
gcloud compute instances create oxy-import --zone=us-central1-a --machine-type=e2-medium \
  --service-account="$sa" --scopes=cloud-platform --image-family=debian-12 --image-project=debian-cloud \
  --boot-disk-size=40GB --boot-disk-type=pd-standard --boot-disk-auto-delete \
  --metadata-from-file=startup-script="$worker" --max-run-duration=12h --instance-termination-action=DELETE
echo "Check https://console.cloud.google.com/storage/browser/$bucket?project=$project for verified.tsv"
