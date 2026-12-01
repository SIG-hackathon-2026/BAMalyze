# Example data

Recreate the BAM file and its index from this directory:

```sh
cat Ecoli.bam.gz.part* | gzip -dc > Ecoli.bam
gzip -dc Ecoli.bai.gz > Ecoli.bai
```

The BAM archive is split into parts to meet GitHub's file size limit.
