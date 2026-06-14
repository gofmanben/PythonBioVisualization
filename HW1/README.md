# BME163 Assignment Week 1

## Assignment Goal

The goal of this assignment is to replicate the provided template image as closely as possible.

## Required Output

The script generates a PNG image at 600 dpi using the `BME163` matplotlib style sheet.

## How to Run

```bash
python Gofman_Benjamin_BME163_Assignment_Week1.py
```

If no output file is provided, the script can use a default output filename.

## Requirements Implemented

```python
plt.style.use('BME163')
```

- Does not use an absolute path for the style sheet
- Figure size is 5 inches wide by 2 inches high
- Left panel is 2 inches wide by 1 inch high
- Right panel is 1 inch wide by 1 inch high
- Saves the output image as a PNG file at 600 dpi
- Uses the required viridis, plasma, and circle RGB colors

## Figure Layout

### Left Panel

The left panel contains:

1. A top horizontal viridis gradient heatmap
2. A black horizontal separator line
3. A bottom diagonal plasma gradient strip

### Right Panel

The right panel contains:

1. A circular ring made from `matplotlib.patches.Wedge`
2. A smooth color transition through the required RB color list
3. The color sequence returns back to RB1

## Colors Used

### Viridis Colors

```python
viridis5 = (253/255, 231/255, 37/255)
viridis4 = (94/255, 201/255, 98/255)
viridis3 = (33/255, 145/255, 140/255)
viridis2 = (59/255, 82/255, 139/255)
viridis1 = (68/255, 1/255, 84/255)
```

### Plasma Colors

```python
plasma5 = (237/255, 252/255, 27/255)
plasma4 = (245/255, 135/255, 48/255)
plasma3 = (190/255, 48/255, 101/255)
plasma2 = (87/255, 0/255, 151/255)
plasma1 = (15/255, 0/255, 118/255)
```

### Circle Colors

```python
RB1  = (225/255, 13/255, 50/255)
RB3  = (239/255, 99/255, 59/255)
RB4  = (244/255, 138/255, 30/255)
RB5  = (248/255, 177/255, 61/255)
RB6  = (143/255, 138/255, 86/255)
RB7  = (32/255, 100/255, 113/255)
RB8  = (42/255, 88/255, 132/255)
RB10 = (84/255, 60/255, 135/255)
RB11 = (110/255, 57/255, 115/255)
RB12 = (155/255, 42/255, 90/255)
RB1  = (225/255, 13/255, 50/255)
```

## Image Comparison

To compare the generated image with the template using ImageMagick:

```bash
magick compare -metric AE -highlight-color red -lowlight-color transparent Assignment1_Template.png Gofman_Benjamin_BME163_Assignment_Week1.png diff.png
```
Output: 74643 (0.0207342)

A lower AE value means the generated image is closer to the template.

## Notes

Small pixel differences may occur because of matplotlib rendering, line widths, antialiasing, and backend differences. The main goal is for the submitted PNG to visually match the provided assignment template.
