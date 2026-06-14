# BME163 / BME263 Week 5 Assignment

## Overview
This script generates a sequence logo visualization of nucleotide frequencies around splice sites.  
It supports two modes:

- **BME163 mode (default)**: reads provided splice-site sequences from FASTA
- **BME263 mode**: extracts splice-site sequences from genome FASTA using BED coordinates

---

## Arguments

| Argument | Description |
|---------|------------|
| `-o`, `--outFile` | Output PNG file |
| `-A`, `--AFile` | A (Adenine) nucleotide image file |
| `-T`, `--TFile` | T (Thymine) nucleotide image file |
| `-G`, `--GFile` | G (Guanine) nucleotide image file |
| `-C`, `--CFile` | C (Cytosine) nucleotide image file |
| `-s`, `--seqFile` | Splice sequences FASTA file (BME163 mode) |
| `-b`, `--bedFile` | BED file with splice coordinates (BME263 mode) |
| `-g`, `--genomeFile` | Genome FASTA `.gz` file (BME263 mode) |
| `-e`, `--bme263` | Enable BME263 mode |

---

## Download Required Genome File

For BME263 mode, download the mouse genome FASTA file using `wget`:

```
wget ftp://ftp.ensembl.org/pub/release-87/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz
```

The script reads the `.fa.gz` file directly, so it does not need to be unzipped.

---

## Usage

### BME163 style
```
python Gofman_Benjamin_BME163_Assignment_Week5.py
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week5.py -s BME163_Input_Data_Week5.fasta -o Gofman_Benjamin_BME163_Assignment_Week5.png -A A.png -T T.png -G G.png -C C.png
```

### BME263 style
```
python Gofman_Benjamin_BME163_Assignment_Week5.py -e
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week5.py -e -b BME163_Input_Data_Week5.bed -g Mus_musculus.GRCm38.dna.primary_assembly.fa.gz -o Gofman_Benjamin_BME263_Assignment_Week5.png -A A.png -T T.png -G G.png -C C.png
```

---

## Behavior

### BME163 Mode
- Reads splice-site sequences from `BME163_Input_Data_Week5.fasta`
- Separates sequences into:
  - 5' splice sites
  - 3' splice sites
- Calculates nucleotide frequencies at each position
- Calculates information content in bits
- Plots stacked nucleotide images to create sequence logos

### BME263 Mode
- Reads genome sequence from `Mus_musculus.GRCm38.dna.primary_assembly.fa.gz`
- Converts Ensembl chromosome names to BED-style names:
  - `1` → `chr1`
  - `X` → `chrX`
  - `MT` → `chrM`
- Reads splice coordinates from `BME163_Input_Data_Week5.bed`
- Extracts 21 bp windows around each splice site:
  - 10 bp upstream
  - splice site position
  - 10 bp downstream
- Reverse-complements 3' splice-site sequences
- Filters out sequences that:
  - are not 21 bp long
  - contain `N`
- Calculates nucleotide frequencies and information content
- Plots sequence logos for 5' and 3' splice sites

---

## Output

- PNG image (600 dpi)
- Uses the `BME163` style sheet
- Figure size: 5” x 2”
- Includes:
  - Left panel: 5'SS sequence logo
  - Right panel: 3'SS sequence logo
  - X-axis: distance to splice site
  - Y-axis: information content in bits
  - Vertical reference line at splice site position 0

---

## Image Comparison (Optional)

Use ImageMagick to compare output with the template image:

```
magick compare -metric AE -highlight-color red -lowlight-color transparent Assignment5_template.png Gofman_Benjamin_BME163_Assignment_Week5.png diff.png
```

or

```
magick compare -metric AE -highlight-color red -lowlight-color black Assignment5_template.png Gofman_Benjamin_BME263_Assignment_Week5.png diff.png
```

AE gives the number of different pixels between the two images.

- BME163 diff: output 0%
- BME263 diff: less than 1% (0.94%)

![Diff](diff.png)
