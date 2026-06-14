# BME163 / BME263 Week 2 Assignment

## Overview
This script generates a publication-quality scatter plot with marginal histograms using input data.  
It supports two modes:

- **BME163 mode (default)**: simple scatter plot (blue points)
- **BME263 mode**: density-based coloring using overlap counts and plasma colormap

---

## Usage

### BME163 style
```
python Gofman_Benjamin_BME163_Assignment_Week2.py
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week2.py -i BME163_Input_Data_1.txt -o Gofman_Benjamin_BME163_Assignment_Week2.png
```

### BME263 style
```
python Gofman_Benjamin_BME163_Assignment_Week2.py -b True
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week2.py -i BME163_Input_Data_1.txt -o Gofman_Benjamin_BME263_Assignment_Week2.png -b True
```

---

## Arguments

| Argument | Description |
|---------|------------|
| `-i`, `--inputFile` | Input data file (default: BME163_Input_Data_1.txt) |
| `-o`, `--outFile`   | Output PNG file |
| `-b`, `--bme263`    | Enable BME263 mode (True/False) |

---

## Output

- PNG image (600 dpi)
- Size: 3” x 3”
- Includes:
  - Main scatter plot
  - Top histogram (green)
  - Left histogram (gray)
  - Optional right color bar (BME263)

---

## Behavior

### BME163 Mode
- Points plotted in blue color
- No density calculation
- Faster execution

### BME263 Mode
- Computes overlap between points
- Colors points using plasma colormap
- Adds right-side color bar
- Slower execution due to density calculation

---

## Image Comparison (Optional)
```
magick compare -metric AE -highlight-color red -lowlight-color transparent Assignment2_163.png Gofman_Benjamin_BME163_Assignment_Week2.png diff.png
```
Output: 159896 (0.0493506)

Lower values indicate closer matches.

BME263 visualization
```
magick compare -metric AE -highlight-color red -lowlight-color transparent Assignment2_263.png Gofman_Benjamin_BME263_Assignment_Week2.png diff.png
```
Output: 203522 (0.0628154)