# plink_IBS_bootstraps.py

This is my fork of a handy script that makes bootstrap distance matrices from a PLINK dataset. The original was written in Python 2, which nobody maintains anymore, so I ported it to Python 3. While I was at it, I also added a block bootstrap option, because resampling SNPs one by one ignores linkage and makes the support values look better than they really are.

## What the script does

For every bootstrap replicate it:

1. resamples your PLINK dataset (`.bed`, `.bim`, `.fam`),
2. runs PLINK's `--distance square 1-ibs flat-missing` to get a pairwise IBS distance matrix, and
3. at the end, puts all the matrices into one PHYLIP file called `infile`, which you can feed to `neighbor`.

PLINK: http://www.cog-genomics.org/plink/1.9/
PHYLIP neighbor: http://evolution.genetics.washington.edu/phylip/doc/neighbor.html

## What I changed from the original

- **Python 3.** `bed.next()` became `next(bed)`, and the `/dev/null` handle is now `subprocess.DEVNULL`. The old conda channel for pyplink is gone, so the install instructions now use `pip`.
- **New `--mode` option.**
  - `snp` (the default) resamples individual SNPs, exactly like the original.
  - `block` resamples whole chromosomes with replacement. A chromosome can be picked twice or not at all, and its SNPs always travel together. It reads the chromosome from the first column of your `.bim` file.

Everything I added or changed is marked with `>>> ADDED` or `>>> CHANGED` in the code, so you can see what differs from the original.

## Why block mode?

Nearby SNPs are inherited together (linkage disequilibrium), so they are not independent observations. If you resample SNPs one at a time, every replicate still contains a bit of every chromosome, the replicates end up too similar, and the bootstrap support comes out too high. When you resample whole chromosomes, the variation between replicates reflects real differences between regions of the genome, which gives more honest support values. If a branch only shows up when certain chromosomes are included, you will see it.

The catch: you need enough chromosomes. With fewer than about 20 the support values come out coarse, and the script will warn you.

## What you need

- Python 3
- PLINK 1.9 in your path
- [pyplink](https://github.com/lemieuxl/pyplink)
- PHYLIP (`neighbor` and `consense`) to make trees from the matrices
- FigTree if you want to look at the final tree

Here is how I set it up with conda:

```
conda create --name plink_bootstraps python=3
conda activate plink_bootstraps
conda install plink -c bioconda
conda install phylip -c bioconda
pip install pyplink
```

## Running it

```
python plink_IBS_bootstraps.py <plink dataset prefix> <number of bootstrap replicates> [--mode snp|block]
```

For example:

```
# SNP-wise, 100 replicates (the default)
python plink_IBS_bootstraps.py mydata 100

# chromosome blocks, 100 replicates
python plink_IBS_bootstraps.py mydata 100 --mode block
```

When it finishes you will have a file called `infile` in the folder you ran it from. It has one distance matrix per replicate.

## Getting a tree you can open in FigTree

This part tripped me up at first, so here it is: **`infile` is not a tree, it is a set of distance matrices, and FigTree cannot open it.** It is the input for PHYLIP. Run these steps in the same folder as `infile`:

1. Build a neighbor-joining tree for each replicate:
   ```
   sudo apt install phylip  ## for linux, check for window and mac
   phylip neighbor
   ```
   In the menu press `M` for multiple data sets and type the number of replicates you used, then `Y` to run. You get `outtree` (one tree per replicate) and `outfile`.

2. Rename the tree file, otherwise the next step overwrites it:
   ```
   mv outtree boot_trees
   ```

3. Make the consensus tree:
   ```
   phylip consense
   ```
   Give it `boot_trees` as the input file and press `Y`. This writes a new `outtree`.

4. Open that new `outtree` in FigTree. In PHYLIP's consensus tree, the number on each internal branch is how many replicates contained that branch. In FigTree, turn on the branch (or node) labels and show the branch lengths to see them.

If you also want a tree with proper branch lengths, run `neighbor` once more, without the `M` option, on a distance matrix made from your full unresampled dataset.

## Things to watch out for

- **Keep sample names to 10 characters or fewer.** PHYLIP only reads the first 10 characters of a name. With a longer ID, `neighbor` reads the rest of the name as a number and stops with an error. Shorten the IDs in your `.fam` file, and check they are still unique afterwards.
- **`--dog` is hardcoded** in the PLINK call. It only sets the chromosome set. For another species, change it to `--chr-set N` (N is the number of autosomes) or use `--allow-extra-chr`.
- **Block mode treats every chromosome label in the `.bim` as a block.** That includes unplaced SNPs (chromosome `0`) and X, Y or mitochondrial entries. If you don't want those, remove them first, for example with `plink --chr 1-N --make-bed`.
- **Replicates can have different numbers of SNPs in block mode**, because chromosomes differ in size. This is normal for a block bootstrap.
- **The `rep*.mdist` files stay in the folder** after the run. They are the per-replicate matrices, and you can delete them once `infile` exists.

## Using this script

Feel free to use it, change it, share it or build on it however you like. If you share it, please keep a credit to the original author and to this fork. The original script's own licence still applies to the original code, so check the `LICENSE` file in this repository.

## Credits

The original script is https://github.com/pdroslva84/plink_IBS_bootstraps. The Python 3 port and the block bootstrap option are from me, in this fork.
