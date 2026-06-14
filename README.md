# Python Bio Visualization

Python projects for scientific and bioinformatics data visualization. This repository contains homework assignments, lecture practice code, reusable plotting helpers, and a final project built with Python, NumPy, and Matplotlib.

## Project Focus

- Scientific plotting with Matplotlib
- Bioinformatics file parsing and visualization
- Genomics-style plots, sequence logos, heatmaps, swarm plots, and genome-browser-style panels
- Command-line Python scripts with `argparse`
- Reusable helper modules for panel layout, color maps, and plotting utilities

## Repository Structure

```text
.
├── HW1/              # Week 1 assignment
├── HW2/              # Week 2 assignment
├── HW3/              # Week 3 assignment
├── HW4/              # Week 4 assignment
├── HW5/              # Week 5 assignment
├── HW6/              # Week 6 assignment
├── HW7/              # Week 7 assignment
├── Lectures/         # Lecture and lesson practice code
└── Final/            # Final visualization project
```

## Requirements

The code mainly uses:

```bash
pip install numpy matplotlib
```

Some scripts also use Python standard-library modules such as `argparse`, `gzip`, `math`, `pathlib`, `subprocess`, and `time`.

## Homework Assignments

| Homework | Main code | Short description |
|---|---|---|
| [HW1](./HW1) | [Week 1 script](./HW1/Gofman_Benjamin_BME163_Assignment_Week1.py) | Introductory Matplotlib figure creation, custom colors, and basic panel drawing. |
| [HW2](./HW2) | [Week 2 script](./HW2/Gofman_Benjamin_BME163_Assignment_Week2.py) | Reads tabular input data and creates a command-line driven visualization. Includes a BME263 wrapper. |
| [HW3](./HW3) | [Week 3 script](./HW3/Gofman_Benjamin_BME163_Assignment_Week3.py) | t-SNE style scatter plotting, cell-type annotation, color mapping, and optional gene-expression visualization. |
| [HW4](./HW4) | [Week 4 script](./HW4/Gofman_Benjamin_BME163_Assignment_Week4.py) | Identity, coverage, and quality visualizations with custom swarm-plot logic. |
| [HW5](./HW5) | [Week 5 script](./HW5/Gofman_Benjamin_BME163_Assignment_Week5.py) | Sequence-logo visualization for splice-site data using FASTA input and nucleotide image panels. |
| [HW6](./HW6) | [Week 6 script](./HW6/Gofman_Benjamin_BME163_Assignment_Week6.py) | Circadian gene-expression visualization, heatmaps, phase data, expression data, and custom colormaps. |
| [HW7](./HW7) | [Week 7 script](./HW7/Gofman_Benjamin_BME163_Assignment_Week7.py) | Multi-panel final-style homework figure using separate modules for panels A, B, C, and D. |

## HW7 Modules

| File | Description |
|---|---|
| [common.py](./HW7/common.py) | Shared pixel-to-point conversion, figure constants, and panel helper functions. |
| [a_panel.py](./HW7/a_panel.py) | Panel A rendering logic for top, left, and main visualization panels. |
| [b_panel.py](./HW7/b_panel.py) | Panel B volcano-style plotting and gene-label parsing. |
| [c_panel.py](./HW7/c_panel.py) | Panel C swarm-plot rendering and group visualization logic. |
| [d_panel.py](./HW7/d_panel.py) | Panel D sequence-logo rendering, splice FASTA parsing, and base-image colorization. |

## Lessons / Lectures

| Lesson | Link | Short description |
|---|---|---|
| Lesson 1 | [Lecture1](./Lectures/Lecture1/lecture1.py) | Basic Matplotlib setup, figures, axes, and simple drawing commands. |
| Lesson 2 | [Lecture2](./Lectures/Lecture2/lecture2.py) | Figure sizing, coordinate systems, and panel layout practice. |
| Lesson 3 | [Lecture3](./Lectures/Lecture3/lecture3.py) | Command-line arguments and basic plotting workflow. |
| Lesson 4 | [Lecture4](./Lectures/Lecture4/lecture4.py) | Data-driven plotting with Matplotlib and NumPy. |
| Lesson 5 | [Lecture5](./Lectures/Lecture5/lecture5.py) | Plotting practice with external helper code and command-line inputs. |
| Lesson 6 | [Lecture6](./Lectures/Lecture6/lecture6.py) | Additional plotting exercises with reusable helper functions. |
| Lesson 7 | [Lecture7](./Lectures/Lecture7/lecture7.py) | Boxplot-style plotting and custom statistical visualization. |
| Lesson 8 | [Lecture8](./Lectures/Lecture8/lecture8.py) | Custom boxplot implementation and Matplotlib styling practice. |
| Lesson 10 | [Lecture10](./Lectures/Lecture9/lecture10.py) | Multi-panel sequence/logo style plotting with parsing and panel helper functions. |
| Lesson 11 | [Lecture11](./Lectures/Lecture11/lecture11.py) | Continued multi-panel visualization practice. |
| Lesson 12 | [Lecture12](./Lectures/Lecture12/lecture12.py) | Uses shared functions for parsing and plotting genomic-style data. |
| Lesson 13 | [Lecture13](./Lectures/Lecture13/lecture13.py) | GTF and PSL parsing practice for genomic annotation and alignment files. |
| Lesson 14 | [Lecture14](./Lectures/Lecture14/lecture14.py) | Genomic parsing and visualization helpers, including live GTF parsing examples. |
| Lesson 15 | [Lecture15](./Lectures/Lecture15/lecture15.py) | Genome-region filtering, overlap logic, swarm plots, and panel finishing utilities. |
| Lesson 16 | [Lecture16](./Lectures/Lecture16/lecture16.py) | Genomic overlap checks and filtering with PSL/GTF helper functions. |
| Lesson 17 | [Lecture17](./Lectures/Lecture17/lecture17.py) | Builds on genome plotting utilities and reusable parsing functions. |
| Lesson 18 | [Lecture18](./Lectures/Lecture18/lecture18.py) | Stacking examples, block parsing, and genome visualization layout logic. |
| Lesson 19 | [Lecture19](./Lectures/Lecture19/lecture19.py) | Advanced genome-style plotting helpers and reusable visualization functions. |
| Lesson 20 | [Lecture20](./Lectures/Lecture20/lecture20.py) | Final lecture utilities for counts, stacking levels, GTF/PSL parsing, and genome panels. |

## Additional Lesson Helper Files

| File | Description |
|---|---|
| [Lecture12/my_functions.py](./Lectures/Lecture12/my_functions.py) | Shared plotting functions for Lecture 12. |
| [Lecture13/live_GTFparsing.py](./Lectures/Lecture13/live_GTFparsing.py) | Live example for parsing GTF annotation files. |
| [Lecture13/live_PSLparsing.py](./Lectures/Lecture13/live_PSLparsing.py) | Live example for parsing PSL alignment files. |
| [Lecture14/live_GTFparsing.py](./Lectures/Lecture14/live_GTFparsing.py) | Additional GTF parsing practice. |
| [Lecture14/my_functions.py](./Lectures/Lecture14/my_functions.py) | Reusable parsing and plotting helper functions. |
| [Lecture15/my_functions.py](./Lectures/Lecture15/my_functions.py) | Helper functions for GTF parsing, PSL parsing, overlap checks, swarm plots, and panel layout. |
| [Lecture16/live_overlapchecks.py](./Lectures/Lecture16/live_overlapchecks.py) | Live overlap-checking example for PSL and GTF records. |
| [Lecture16/my_functions.py](./Lectures/Lecture16/my_functions.py) | Reusable genome plotting and overlap helper functions. |
| [Lecture17/my_functions.py](./Lectures/Lecture17/my_functions.py) | Shared plotting functions used by Lecture 17. |
| [Lecture18/my_functions.py](./Lectures/Lecture18/my_functions.py) | Adds block-info parsing and genome visualization helpers. |
| [Lecture18/stacking_example.py](./Lectures/Lecture18/stacking_example.py) | Example script for stacking and label-placement logic. |
| [Lecture19/my_functions.py](./Lectures/Lecture19/my_functions.py) | Shared helper functions for Lecture 19. |
| [Lecture20/my_functions.py](./Lectures/Lecture20/my_functions.py) | Count plotting, stacking-level assignment, and genome parsing helpers. |

## Final Project

| File | Description |
|---|---|
| [Final project](./Final/Gofman_Benjamin_BME163_Assignment_Final.py) | Multi-panel genomics visualization using GTF and PSL parsing, row assignment, transcript models, alignments, and sequence-logo panels. |
| [Final extra credit](./Final/Gofman_Benjamin_BME263_Assignment_Final_Extra_2.py) | Extends the final figure layout with an additional intron-length panel. |

## Running Scripts

Most assignment scripts can be run from the command line and write an output image file.

Example:

```bash
python HW3/Gofman_Benjamin_BME163_Assignment_Week3.py -o week3.png
```

Some scripts expect assignment input files in the working directory. Place the required input files next to the script or pass paths with the provided command-line arguments.

## Notes

- Generated Python cache files should not be committed.
- Course-provided helper or secret-code files should be reviewed before publishing publicly.
- Input data files may be required to reproduce every figure.
