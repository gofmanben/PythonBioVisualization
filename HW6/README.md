# BME163 / BME263 Week 6 Assignment

## Overview
This script generates a heatmap visualization of circadian gene-expression data.

It supports two modes:

- **BME163 mode (default)**: generates the left rectangular heatmap panel
- **BME263 mode**: generates both the left heatmap and the circular heatmap panel

The goal of the assignment is to reproduce the provided Assignment 6 template image as closely as possible.

---

## Arguments

| Argument | Description |
|---------|------------|
| `-o`, `--outFile` | Output PNG file |
| `-p`, `--phaseFile` | Peak phase input file |
| `-e`, `--expFile` | Gene-expression input file |
| `-g`, `--genes` | Comma-separated list of genes to label |
| `-b`, `--bme263` | Enable BME263 circular heatmap mode |

---

## Input Files

The script uses two tab-separated input files:

- `BME163_Input_Data_Assignment6.phase`
- `BME163_Input_Data_Assignment6.exp`

---

## Colormap

The script uses the provided viridis colormap from:
- `colormaps.py`

---

## Usage

### BME163 style

```bash
python Gofman_Benjamin_BME163_Assignment_Week6.py
```

or

```bash
python Gofman_Benjamin_BME163_Assignment_Week6.py -o Gofman_Benjamin_BME163_Assignment_Week6.png -p BME163_Input_Data_Assignment6.phase -e BME163_Input_Data_Assignment6.exp -g Arntl,Clock,Dbp,Per1,Per2,Per3,Nr1d1,Insig2,Cry1
```

### BME263 style

```bash
python Gofman_Benjamin_BME163_Assignment_Week6.py --bme263
```

or

```bash
python Gofman_Benjamin_BME163_Assignment_Week6.py --bme263 -o Gofman_Benjamin_BME263_Assignment_Week6.png -p BME163_Input_Data_Assignment6.phase -e BME163_Input_Data_Assignment6.exp -g Arntl,Clock,Dbp,Per1,Per2,Per3,Nr1d1,Insig2,Cry1
```

or

```bash
python Gofman_Benjamin_BME263_Assignment_Week6.py
```

---

## Behavior

### BME163 Mode
- Reads circadian phase values
- Reads expression values
- Normalizes expression data to 0–100
- Sorts genes by `Peak_phase(CT)`
- Draws rectangular heatmap
- Draws viridis color scale
- Labels selected genes

### BME263 Mode
Includes everything from BME163 mode plus:
- Circular heatmap panel
- Circular gene labels and tick marks
- Radial CT bands
- Circular rendering using `Wedge` patches

---

## Output

- PNG image (600 dpi)
- Uses `BME163` matplotlib style sheet
- Figure size: 5” x 3”

### Left Panel
- Rectangular heatmap
- CT values on x-axis
- Gene labels on y-axis

### Middle Panel
- Viridis Min/Max color scale

### Right Panel (BME263)
- Circular heatmap
- Same gene ordering as left panel
- Eight radial CT bands
- Circular gene labels and tick marks

---

## Image Comparison (Optional)

```bash
magick compare -metric AE -highlight-color red -lowlight-color transparent Assignment6_template.png Gofman_Benjamin_BME263_Assignment_Week6.png diff.png
```
547473 (0.101384)

AE gives the number of different pixels between the two images ~ 1%.

```bash
magick compare -metric RMSE Assignment6_template.png Gofman_Benjamin_BME263_Assignment_Week6.png miff:- | magick - -colorspace gray -posterize 3 ( xc:"#00FF00" xc:"#FF0000" xc:"#000000" +append ) -clut diff.png
```
5103.5 (0.0778745)
