# plink_IBS_bootstraps.py

A script to calculate pairwise distance matrices on a PLINK dataset with bootstrap replicates.

Performs bootstrap replicates of a PLINK dataset (bed, bim, fam) [http://www.cog-genomics.org/plink/1.9/], calculates a pairwise Identity by State (IBS) distance matrix for each replicate using the `--distance square 1-ibs flat-missing` command and combines the output into a single PHYLIP file (multiple matrix file for input in `neighbor`) [http://evolution.genetics.washington.edu/phylip/doc/neighbor.html].

**This version runs on Python 3** (the original script was written in Python 2, which is no longer maintained) and has an option to bootstrap either by **SNPs** or by **chromosome blocks**.

## What is new in this version

* Ported to Python 3 (`next(bed)` instead of `bed.next()`, `subprocess.DEVNULL` instead of an unclosed `/dev/null` handle, updated install instructions).
* New `--mode` option:
  * `snp` (default): resample individual SNPs with replacement (the original behaviour).
  * `block`: resample whole chromosomes with replacement. The chromosome of each SNP is taken from the first column of the `.bim` file, and SNPs on the same chromosome stay together. This respects linkage between nearby SNPs and gives more realistic (less over-confident) support values than SNP-wise resampling. 

All changes relative to the original script are marked with `>>> ADDED` or `>>> CHANGED` comments in the code.

## Requirements

* Python 3
* PLINK 1.9 (in system path)
* pyplink (https://github.com/lemieuxl/pyplink), which also brings in numpy and pandas

To set up a conda environment with these requirements:

```
$ conda create --name plink_bootstraps python=3
$ conda activate plink_bootstraps
$ conda install plink -c bioconda
$ pip install pyplink
```

## Usage

```
$ python plink_IBS_bootstraps.py <plink dataset prefix> <number of desired bootstrap replicates> [--mode snp|block]
```

Examples:

```
# SNP-wise bootstrap, 100 replicates (default mode)
$ python plink_IBS_bootstraps.py mydata 100

# chromosome-block bootstrap, 100 replicates
$ python plink_IBS_bootstraps.py mydata 100 --mode block
```

The output is a file called `infile` in the current directory: a multiple-matrix PHYLIP file with one distance matrix per replicate, ready for `neighbor` (choose the option to analyse multiple data sets) and then `consense`.

## Notes

* **Block mode needs enough chromosomes.** With fewer than about 20 chromosomes (blocks) the script prints a warning, because bootstrap support values become coarse. Every chromosome label in the `.bim` file counts as a block, so remove unplaced SNPs (chromosome `0`) and sex or mitochondrial chromosomes beforehand if you do not want them, for example with `plink --chr 1-N --make-bed`.
* **Species setting.** The PLINK call in the script contains `--dog`. For other species change it to the right chromosome set (for example `--chr-set N`) or use `--allow-extra-chr`.
* **Sample names.** PHYLIP `neighbor` only reads the first 10 characters of a name, so keep sample IDs short and unique.
* In block mode the number of SNPs can differ between replicates, because chromosomes differ in size.
* the 20 chromosome is base on intituation, not decided base on maths, so use at least more than 20 chromosome, if you have less, you can use block base methods, like divide chromosome into multiple block like 5 cm, if you can not do, just email me, i might help or suggest some ideas. 

## Use, modification and redistribution

The Python 3 port and the `--mode` option added in this fork are shared freely: you are welcome to use this script, modify it, redistribute it, or build on it for any purpose, with credit to the original author and to this fork. The original script's own licence terms continue to apply to the original code; see the `LICENSE` file in this repository. 

## Credits

Original script: (https://github.com/pdroslva84/plink_IBS_bootstraps). i have just added the Python 3 func and block-bootstrap option. 
