# kmer_counter

Count kmers in regions or at SNVs or at indel breakpoints.

## Requirements

kmer_counter requires Python 3.10 or above.

## Installation

With `pip`:
```bash
pip install kmer_counter
```

With [`pipx`](https://github.com/pipxproject/pipx):
```bash
pipx install kmer_counter
```

## Usage

### Input files

**Positions files** (used by `snv` and `indel`) are whitespace-separated text files where the first four columns are: chromosome, position, reference allele and alternative allele. **Positions are 1-based**, so the first base of a chromosome has position 1. For example:

```
chr1  1000000  A  G
chr1  1000200  G  C
chr1  1000300  A  T
chr1  1000500  C  G
```

Additional columns, empty lines and lines starting with "#" are ignored. The reference allele must match the reference genome; variants where it doesn't are skipped with a warning.

VCF files can't be used directly, because their third column is the variant ID. Convert them first, for example with [bcftools](https://samtools.github.io/bcftools/):
```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' {variants}.vcf.gz > {variants}.txt
```
kmer_counter stops with an error if it sees a VCF header line (`#CHROM POS ID ...`).

**BED files** (used by `background --bed`) use 0-based, half-open coordinates, as usual for BED files. Empty lines and lines starting with "#", "track" or "browser" are ignored.

**bedGraph files** (used by `background --bedgraph`) have four columns: chromosome, start, end and value, with the same coordinates as BED files. The values must be non-negative integers ("3.0" is accepted as 3).

BED and bedGraph files are read line by line instead of being loaded into memory, so they must be **sorted**: all intervals on a chromosome together and ordered by start, as `sort -k1,1 -k2,2n` does (the order of the chromosomes doesn't matter). The intervals must not overlap. kmer_counter stops with an error, without writing any counts, if a file is not sorted or has overlapping intervals. Overlapping BED intervals can be merged with `bedtools merge`.

Positions files, BED files and bedGraph files may be gzipped (if the name ends in `.gz`), and `-` reads from standard input.

**Reference genomes** must be in 2bit format. 2bit files can be downloaded from
`https://hgdownload.cse.ucsc.edu/goldenpath/{genome}/bigZips/{genome}.2bit`, where `{genome}` is a valid UCSC genome assembly name (for example "hg38").

Other assemblies, such as de novo assemblies, can be converted from FASTA with UCSC's `faToTwoBit` (available from bioconda as `ucsc-fatotwobit`):
```bash
faToTwoBit -long {assembly}.fa {assembly}.2bit
```
`-long` is needed when the assembly has more than 4 Gb of sequence, for example a diploid human assembly; kmer_counter reads both kinds of 2bit file. The sequence names are the first word of each FASTA header, as in BAM and VCF files made with common aligners. faToTwoBit stores IUPAC ambiguity codes (R, Y, ...) as N, so k-mers that contain them are skipped.

### Counting k-mers at SNVs
To count the 3-mers at the SNVs in a positions file:
```bash
kmer_counter snv {genome}.2bit {snv_file}
```
The k-mer is centred on the SNV, and `--radius R` (default 1) sets how many bases are included on each side, so the k-mers have length 2R+1. If the reference base is G or T, the reverse complement of the k-mer is counted, so the middle base of every counted k-mer is A or C. Variants that are not SNVs are ignored with a warning.

### Counting k-mers in genomic regions
To count all 5-mers in a BED file called `{regions}.bed`:
```bash
kmer_counter background --bed {regions}.bed --radius 2 {genome}.2bit
```
Instead of `--bed`, `--all_autosomes` counts all autosomes, meaning all chromosomes whose name is a number, optionally prefixed by "chr" (1, 2, ... or chr1, chr2, ...).

To count each position a different number of times, give a bedGraph file with `--bedgraph` instead of `--bed`. Each position is counted as many times as its value, and positions that are not in the file (or have value 0) are not counted:
```bash
kmer_counter background --bedgraph {weights}.bedgraph --radius 2 {genome}.2bit
```
This gives the right denominator when mutations are pooled from samples where different parts of the genome could be called. If the value of each position is the number of samples in which a mutation there could have been detected, the background counts match the pooled mutation counts. With one BED file of callable regions per sample, `bedtools multiinter` makes such a bedGraph:
```bash
bedtools multiinter -i sample1.bed sample2.bed sample3.bed | cut -f1-4 > callable.bedgraph
```

With `--radius R`, the k-mers have length 2R+1. To count k-mers that are not centred on the position, use `--before_after X Y` instead, which counts from X bases before to Y bases after each position (k-mers of length X+Y+1). For example, to count 4-mers:
```bash
kmer_counter background --bed {regions}.bed --before_after 2 1 {genome}.2bit
```

How k-mers are reverse complemented is set with `--reverse_complement_method`:

| Method | What is counted |
|---|---|
| `none` | Every k-mer unchanged. Default with `--before_after`. |
| `middle` | The reverse complement if the base at the position is G or T. This is the middle base with `--radius`, and base X+1 with `--before_after`. Default with `--radius`. |
| `lexicographic` | The lexicographically smaller of the k-mer and its reverse complement. |
| `both` | Both the k-mer and its reverse complement. |

### Counting k-mers at indels
To count the insertion breakpoint 4-mers for each insertion in a positions file:
```bash
kmer_counter indel -r 2 --sample {genome}.2bit {variants} ins
```
And for deletion start breakpoints:
```bash
kmer_counter indel -r 2 --sample {genome}.2bit {variants} del_start
```
This will produce 2 counts for each deletion; one for the start breakpoint and one for the reverse complement of the k-mer at the end breakpoint.

The k-mers are centred on the breakpoint, and `--radius R` (default 1) sets how many bases are included on each side, so the k-mers have length 2R. The breakpoint types are `ins` (insertions), `del_start` and `del_end` (the start or end breakpoint of deletions), `del` (both deletion breakpoints) and `all`.

Indels must be left-aligned (as produced by, for example, `bcftools norm`). An indel in a repeat can often be placed at several positions. By default every possible position gets a fraction of the count, so the counts are not integers. With `--sample`, one of the possible positions is chosen at random instead. Use `--seed` to make the random choices reproducible. Variants that are not indels, and complex variants, are ignored with a warning.

### Counting only the variants inside regions
`snv` and `indel` can skip the variants outside a set of regions, so the mutation counts and the background counts use the same regions:
```bash
kmer_counter snv --bed {regions}.bed -r 2 {genome}.2bit {snv_file}
kmer_counter indel --bedgraph {weights}.bedgraph -r 2 --sample {genome}.2bit {variants} ins
```
With `--bedgraph`, intervals with value 0 count as outside. An indel is inside if its anchor base (the position in the positions file) is.

The region file and the variants are both read as streams, without loading either into memory, so both must be sorted in the same order: by chromosome name in byte order, then by position. `LC_ALL=C sort -k1,1 -k2,2n` sorts both kinds of file that way (for the background counts the order of the chromosomes doesn't matter, but here it does):
```bash
LC_ALL=C sort -k1,1 -k2,2n {regions}.bed > {regions}.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n {snv_file} > {snv_file}.sorted
```
kmer_counter stops with an error if either file is out of order. The numbers of variants inside and outside the regions are written to standard error.

### Output
The counts are written to standard output, one k-mer per line, sorted by k-mer:
```
ACA 12
ACC 7
...
```
Only k-mers that were seen are written, unless `--include_zeros` is used; then every possible k-mer is written, with count 0 for those that were not seen.

Positions whose k-mer would extend beyond the end of a chromosome, or contains an N, are skipped without a warning. Warnings about skipped variants (reference mismatches, unknown chromosomes, non-SNVs etc.) are written to standard error.

The exit code is 0 on success, 1 if an input file is malformed (for example overlapping BED intervals) and 2 for usage errors (for example a missing file or invalid option).


## Development

For development we use [uv](https://docs.astral.sh/uv/) to handle dependencies. Clone the repository and install the project with all its dependencies in a virtual environment (`.venv`):
```bash
git clone https://github.com/BesenbacherLab/kmer_counter.git
cd kmer_counter
uv sync
```

The code is installed in editable mode, so changes take effect without reinstalling. To run the tool in this environment:
```bash
uv run kmer_counter -h
```
or, from any directory, with the full path `/path/to/kmer_counter/.venv/bin/kmer_counter`.

Run the tests on all supported Python versions with:
```bash
make setup   # once, creates an environment for each Python version
make test
```

Add a dependency (here numpy) with:
```bash
uv add numpy
```

The version number is set in `pyproject.toml`. To make a new version, bump it with `uv version` (which also updates `uv.lock`), commit, tag the commit and publish it to PyPI:
```bash
uv version --bump minor    # or --bump patch / --bump major
git commit -am "chore: version $(uv version --short)"
git tag $(uv version --short)
git push && git push --tags
uv build && uv publish
```
