# BME163 / BME263 Week 4 Assignment

## Overview
This script generates a swarm plot visualization of sub-read percent identity grouped by coverage bins.  
It supports two modes:

- **BME163 mode (default)**: fixed color per coverage bin
- **BME263 mode**: quality-based coloring using a custom plasma colormap

---

## Arguments

| Argument | Description |
|---------|------------|
| `-i`, `--identFile` | Percent identity file |
| `-c`, `--coverFile` | Coverage file |
| `-q`, `--qualityFile` | Quality file (BME263 only) |
| `-o`, `--outFile` | Output PNG file |
| `-m`, `--markerSize` | Marker size (BME163 only, default=2) |
| `-b`, `--bme263` | Enable BME263 mode |

---

## Usage

### BME163 style
```
python Gofman_Benjamin_BME163_Assignment_Week4.py
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week4.py -i BME163_Input_Data_Week4.ident -c BME163_Input_Data_Week4.cov -o Gofman_Benjamin_BME163_Assignment_Week4.png
```

### BME263 style
```
python Gofman_Benjamin_BME163_Assignment_Week4.py -b
```
or
```
python Gofman_Benjamin_BME163_Assignment_Week4.py -i BME163_Input_Data_Week4.ident -c BME163_Input_Data_Week4.cov -q BME163_Input_Data_Week4.quals -o Gofman_Benjamin_BME263_Assignment_Week4.png -b
```

The time executed is: 80.1207 seconds

---

## Behavior

### BME163 Mode
- Groups subreads into coverage bins:
  - 1-3
  - 4-6
  - 7-9
  - \>=10
- Plots percent identity as the y-value in each swarm plot
- Uses a swarm plot algorithm to reduce overlap between points
- Colors each coverage bin with a fixed color
- Subsamples to 500 points per coverage bin
- Uses markersize = 2 and markeredgewidth = 0

### BME263 Mode
- Uses the same swarm plot layout
- Plots 5000 points per coverage bin
- Uses markersize = 0.5
- Colors points by read quality score
- Uses a custom 2000-step plasma colormap
- Displays a right-side color bar for read quality
- Uses optimized collision detection for faster plotting

---

## Swarm Plot Implementation

The swarm plot function computes x-offsets for each percent identity value so that points do not overlap.

The function:
- Converts marker size from points to inches
- Checks possible x-positions around the center of each coverage bin
- Uses percent identity as the y-coordinate
- Stops when a point cannot be placed within the allowed horizontal space
- Prints the required message:

```
[number] of points could not be plotted at position [position]
```

---

## Output

- PNG image (600 dpi)
- Uses the `BME163` style sheet
- Figure size: 6” x 2.5”
- Includes:
  - X-axis: subread coverage bins
  - Y-axis: identity (%)
  - Swarm plot for each coverage bin
  - BME263 only: right-side quality color bar

---

## Notes

- Subread IDs are used as the primary key to keep identity, coverage, and quality data aligned.
- Input IDs are sorted to make output deterministic.
- Subsampling is reproducible using a fixed random seed.
- BME263 mode uses optimization because it plots many more points.

---

## Image Comparison (Optional)

Use ImageMagick to compare output with the template image:

```
magick compare -metric AE -highlight-color red -lowlight-color black Assignment4_template_BME163.png Gofman_Benjamin_BME163_Assignment_Week4.png diff.png

338261 (0.0626409)

magick compare -metric AE -highlight-color red -lowlight-color black Assignment4_template_BME263.png Gofman_Benjamin_BME263_Assignment_Week4.png diff.png

492542 (0.0912115)
```

AE gives the number of different pixels between the two images.

- BME163 diff: ≈ 6.26%
- BME263 diff: ≈ 9.12%

![Diff](diff.png)
