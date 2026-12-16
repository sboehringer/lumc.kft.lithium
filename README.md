# Analysis & Results for Genetic associations of Lithium homeostasis genes with Alzheimer's

## Analysis

The analysis can be run from the project directory as follows:

```
python3 lithium.py --reuse --ldlink-token <mytoken> --outdir results  --dbsnp-dir results/hg38 --gwas-id GCST90704648 
```

Help is provided using

```
python3 lithium.py -h
```

## Results

Intermediate results are stored in the folder given by `--outdir`

For each stage of the analysis intermediate results are stored. These results are reused by option `--reuse`. For a full reproduction, `--reuse` must not be used. The dbsnp database for mapping `hg38` is not included in the repository (27Gb).

