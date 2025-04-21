
## Pipeline overview

### CNV
mapping reads
rmdup
bam2bed
qc cnv
call_cnv


### Tx
Follow the Louisa pipeline
qc tx



## Steps to build the pipeline

Prepare the a test input dataset

Get all the scripts, and put them into one file

Write the pipeline with snakemake

Debug

Put everythine in singularity (learn singularity)


## apptainer


Build

```sh
apptainer build --sandbox toolchain/ toolchain.def
```


Interactive shell

```sh
apptainer shell \
  --writable \
  --bind $(pwd):/workspace \
  --pwd /workspace \
  toolchain/
```



