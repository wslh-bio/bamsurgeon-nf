# bamsurgeon-nf

### Usage
The pipeline is designed to start from a **single** sorted BAM file. Start the pipeline using:
```
nextflow bamsurgeon-nf.nf --bam_path [path-to-sorted-BAM] --outdir [path-to-outdir] -profile [docker,singularity,aws]
```