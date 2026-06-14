# BME163 / BME263 Week 3 Assignment

## Overview
This script generates a two-panel tSNE visualization of single-cell data using input files.  
It supports two modes:

- **BME163 mode (default)**: density-based coloring using local neighborhood counts
- **BME263 mode**: gene expression-based coloring using normalized expression values

---

## Arguments

| Argument | Description |
|---------|------------|
| `-p`, `--posFile` | Position file (tSNE coordinates) |
| `-c`, `--celltypeFile` | Cell type annotation file |
| `-o`, `--outFile` | Output PNG file |
| `-e`, `--exprFile` | Expression file (BME263 only) |
| `-g`, `--gene` | Gene name to visualize (BME263 only) |
| `-b`, `--bme263` | Enable BME263 mode |

---

## Usage

### BME163 style
```
python Gofman_Benjamin_BME163_Assignment_Week3.py
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week3.py -p BME163_Input_Data_Week3.position.tsv -c BME163_Input_Data_Week3.celltype.tsv -o Gofman_Benjamin_BME163_Assignment_Week3.png
```

### BME263 style
```
python Gofman_Benjamin_BME163_Assignment_Week3.py -b True
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week3.py -p BME163_Input_Data_Week3.position.tsv -c BME163_Input_Data_Week3.celltype.tsv -e BME163_Input_Data_Week3.expression.csv -g CD7 -o Gofman_Benjamin_BME263_Assignment_Week3.png -b True
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week3.py -p BME163_Input_Data_Week3.position.tsv -c BME163_Input_Data_Week3.celltype.tsv -e BME163_Input_Data_Week3.expression.csv -g BEND5 -o Gofman_Benjamin_BME263_BEND5_Assignment_Week3.png -b True
```

---

## Edge Case: Gene Not Found

If a gene specified with the -g argument is not present in the expression file, the script will raise an error and stop execution.

```
python Gofman_Benjamin_BME163_Assignment_Week3.py -p BME163_Input_Data_Week3.position.tsv -c BME163_Input_Data_Week3.celltype.tsv -e BME163_Input_Data_Week3.expression.csv -g BEN -o Gofman_Benjamin_BME263_BEN_Assignment_Week3.png -b True
```

## Output
ValueError: Gene not found in expression file: **BEN**

---

## Behavior

### BME163 Mode
- Computes local density based on nearby points
- Converts marker size from points to inches for accurate distance calculation
- Colors points using viridis-like colormap (0–100 scale)
- Removes marker borders for dense visualization

### BME263 Mode
- Extracts expression values for selected gene
- Normalizes values to range 0–100
- Colors points using plasma colormap
- Displays original min/max expression values on color bar

---

## Output

- PNG image (600 dpi)
- Size: 5” x 3”
- Includes:
  - Left panel: cells colored by cell type
  - Right panel: density (BME163) or gene expression (BME263)
  - Right-side color bar


## Create a red-on-black diff image and thresholded diff image
- Use ImageMagick to read metadata from the assignment template image:
```
magick identify Assignment3_template_BME163.png
Output:
Assignment3_template_BME163.png PNG 3000x1800 3000x1800+0+0 8-bit sRGB 531463B 0.000u 0:00.000
```

-  Use ImageMagick to read metadata from the student output image:
```
magick identify Gofman_Benjamin_BME163_Assignment_Week3.png
Output:
Gofman_Benjamin_BME163_Assignment_Week3.png PNG 3000x1800 3000x1800+0+0 8-bit sRGB 507944B 0.000u 0:00.000
```

-  Use ImageMagick to compare output with the template image:
```
magick compare -metric AE -highlight-color red -lowlight-color black Assignment3_template_BME163.png Gofman_Benjamin_BME163_Assignment_Week3.png diff.png
Output:
192186 (0.03559)
```
or
```
magick compare -metric AE -highlight-color red -lowlight-color black Assignment3_template_BME263.png Gofman_Benjamin_BME263_Assignment_Week3.png diff.png
Output:
267944 (0.0496193)
```
AE = 0.03559 → 3.5%
![Diff](diff.png)  
