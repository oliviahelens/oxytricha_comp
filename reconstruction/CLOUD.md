# Oxytricha archive on Google Cloud

This import copies the 21 FASTQ files in [datasets.tsv](datasets.tsv) from ENA to a new private Cloud Storage bucket. A billing-enabled Google Cloud project is required. The files total 52.16 GB compressed. The code and manifest are public. No account details or keys should be added to GitHub.

## Choose a project

Use a dedicated personal project with billing active, the default VPC, and permission to enable APIs, create service accounts, and provision storage and compute. The project ID is the text identifier, distinct from the project number or display name. List accessible projects with this command.

```bash
gcloud projects list
```

## Start the import

From the repository root in Cloud Shell, replace PROJECT_ID with the chosen ID. Running the following command creates billable Google Cloud resources.

```bash
bash reconstruction/cloud-import.sh PROJECT_ID
```

The script enables Compute Engine, Cloud Storage, and IAM. It creates a Standard bucket in us-central1 with public access prevention, a dedicated service account with object creator and viewer permissions on that bucket, and one e2-medium VM with a 40 GB temporary boot disk. The VM and its boot disk are scheduled for deletion after 12 hours, even if the import finishes early. This limits compute time, with ongoing charges for stored data. The bucket and service account remain. Regional storage is roughly $1 per month at current list prices for the raw files alone. Compute, disk, public IP, operations, and any applicable network charges are separate.

## Check completion

After the VM is created the terminal may be closed. The script prints the bucket link. An object named verified.tsv appears at the bucket root only after size and MD5 checks for all 21 objects pass. For logs while the VM exists, run the following command in Cloud Shell.

```bash
gcloud compute instances get-serial-port-output oxy-import --zone=us-central1-a --project=PROJECT_ID
```

If the transfer is incomplete when the machine expires, the verified files stay in the bucket. A second billed import is optional. It requires explicit action and starts a new 12-hour window. From the repository root, use `bash reconstruction/cloud-import.sh PROJECT_ID --resume` only after the initial VM has gone and the dedicated bucket and service account exist. Previously verified objects are skipped. Any partially downloaded file on the deleted boot disk must be downloaded again.
