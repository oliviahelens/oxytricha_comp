# Complete Oxytricha sequencing runs

The [manifest](datasets.tsv) covers the 12 runs used in the reconstruction study. Both files of every paired run are included. ENA supplied the FASTQ URLs, compressed byte counts, and file MD5 checksums. The manifest lists **52,157,851,793 bytes in 21 files**. The raw data are hosted at ENA. Only the manifest and retrieval software are tracked here.

| Group | Runs | Compressed GB |
|---|---|---:|
| MIC | SRR1013484, SRR1013495, SRR33790091 | 30.40 |
| MAC | SRR578165, SRR578166, SRR5003590 | 8.34 |
| RNA | SRR3937961 through SRR3937966 | 13.41 |

## Fetch or verify

From this directory with Python 3.10 or newer and at least 53 GB free for the archive alone, choose a persistent filesystem for the destination. Leave more space for alignment files. Keep archive.py and datasets.tsv together.

```bash
python -m pip install requests
python archive.py /path/to/oxytricha
python archive.py /path/to/oxytricha --verify
```

If interrupted, repeat the download command with the same directory. Each file is fetched in byte ranges and its .part suffix is removed only after the size and checksum match ENA. Complete files are rechecked. Run only one downloader per destination at a time. If a file is reported corrupt, move it aside before retrying. A checksum failure can also mean the source has changed.

For a subset, append `--only MIC`, `--only MAC RNA`, or `--only SRR1013484 SRR3937965`. Use `--workers 1` to reduce simultaneous transfers.

## Analysis scope

The original [run.sh](run.sh) deliberately reproduces the prefix study. It does not automatically consume the complete archive. For full-depth analyses, use the original compressed FASTQ names and track the number of records independently for each file. Keep mates paired by read identifier, and collapse PacBio passes by molecule. The six genome assemblies and Oxytricha annotations are separately specified in [METHODS.md](METHODS.md).
