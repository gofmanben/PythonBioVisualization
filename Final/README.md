# BME163 / BME263 Final Assignment

## Overview
This script generates a genome browser–style visualization for a specified region of interest (ROI) in the mouse genome.

It parses:
- GTF annotation file (transcripts, exons, CDS)
- Two PSL alignment files (read alignments)

The output is a four-panel figure showing transcript structure and read coverage across the ROI.

---

## Arguments

| Argument | Description |
|---------|------------|
| `-o`, `--outFile` | Output PNG file |
| `-f1` | PSL file for second panel |
| `-f2` | PSL file for third and bottom panels |
| `-g`, `--gtfFile` | GTF annotation file |
| `-c`, `--coordinates` | Region of interest (format: `chr:start-end`) |

---

## Usage

Basic:
```
python Gofman_Benjamin_BME163_Assignment_Final.py
```
Full example:
```
python Gofman_Benjamin_BME163_Assignment_Final.py -f1 BME163_Input_Data_Final_1.psl -f2 BME163_Input_Data_Final_2.psl -g gencode.vM12.annotation.gtf -c chr7:45232000-45241000 -o Gofman_Benjamin_BME163_Assignment_Final.png
```
---

## Figure Layout

The figure consists of four vertically stacked panels:

### Top Panel (Panel 3)
- GTF annotations
- Grey color
- Sorted by start
- Transcript connector height = 0.05
- Exons height = 0.25
- CDS height = 0.5

### Second Panel (Panel 2)
- PSL file 1
- Orange color
- Sorted by end
- Full-length connector (start → end)
- Block height = 0.5

### Third Panel (Panel 1)
- PSL file 2
- Blue color
- Sorted by start
- Connectors drawn only between blocks (introns)
- Block height = 0.5
- Connector height = 0.05

### Bottom Panel (Panel 0)
- Coverage histogram from PSL file 2
- 1 bp resolution bins
- Blue color
- No outline

---

## Output

- PNG image (2400 dpi)
- Figure size: 5 × 6 inches
- Genome browser–style layout matching the template

---

## Image Comparison (Optional)
```
magick compare -metric AE -highlight-color red -lowlight-color black Final_assignment_template.png Gofman_Benjamin_BME163_Assignment_Final.png diff.png
```
Output: 139 (8.04398e-07)
This corresponds to approximately **0.00008% difference**, which is effectively a perfect match.

Lower values indicate closer matches.

Alternative visualization (transparent differences):
```
magick compare -metric AE -highlight-color red -lowlight-color transparent Final_assignment_template.png Gofman_Benjamin_BME163_Assignment_Final.png diff_163.png


magick compare -metric AE -highlight-color red -lowlight-color transparent Final_assignment_template.png Gofman_Benjamin_BME263_Assignment_Final_Extra_2.png diff_263.png
```

Online tool (optional):
[DiffChecker.com](https://www.diffchecker.com/image-compare/)