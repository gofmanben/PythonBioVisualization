# import our libraries
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import matplotlib.patheffects as path_effects
import numpy as np

# Import the library
import argparse

# Create a parser
parser = argparse.ArgumentParser()

# Add an argument to detect from the command line.
# The name after the “dash-dash” specifies the variable name to access
parser.add_argument('--outFile','-o' ,type=str,action='store',help='Output PNG file')
parser.add_argument('--posFile','-p' ,type=str,action='store',default='BME163_Input_Data_Week3.position.tsv',help='Position file (tSNE coordinates)')
parser.add_argument('--celltypeFile','-c' ,type=str,action='store',default='BME163_Input_Data_Week3.celltype.tsv',help='Cell type annotation file')
parser.add_argument('--bme263', '-b', type=bool, action='store', help='Enable BME263 mode', default=False)
parser.add_argument('--exprFile','-e' ,type=str,action='store',default='BME163_Input_Data_Week3.expression.csv',help='Expression file (BME263 only)')
parser.add_argument('--gene', '-g', type=str, action='store',default='CD7',help='Gene name to visualize (BME263 only)')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile
posFile=args.posFile
celltypeFile=args.celltypeFile
bme263Style = args.bme263
exprFile=args.exprFile
gene=args.gene

if outFile is None:
    outFile = parser.prog.split('.')[0] + '.png'

# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
figureWidth  = 5
figureHeight = 3

# Create the figure
fig = plt.figure(figsize=(figureWidth,figureHeight))

# Remember to use 'BME163' as your style sheet. Do not use an absolute path.
plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panelWidth  = 1.5
panelHeight = 1.5

# Convert to relative (0–1) coordinates required by matplotlib
relativePanelWidth  = panelWidth  / figureWidth
relativePanelHeight = panelHeight / figureHeight

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel1 = plt.axes([0.5 / figureWidth, 0.5 / figureHeight, relativePanelWidth, relativePanelHeight])
panel2 = plt.axes([2.5 / figureWidth, 0.5 / figureHeight, relativePanelWidth, relativePanelHeight])
panel3 = plt.axes([4.0 / figureWidth, 1.1 / figureHeight, 0.1 / figureWidth, 0.3 / figureHeight])

# =========================
# LOAD DATA - BME163_Input_Data_Week3.celltype.tsv
# =========================
barcode_to_celltype = {}
with open(celltypeFile) as f:
    f.readline()
    for line in f:
        if line.strip():
            cell_id, celltype, barcode = line.rstrip('\n').split('\t')
            barcode_to_celltype[barcode] = celltype

# =========================
# LOAD DATA - BME163_Input_Data_Week3.position.tsv
# =========================
points = []
with open(posFile) as f:
    for line in f:
        if line.strip():
            barcode, x, y = line.rstrip('\n').split('\t')
            if barcode in barcode_to_celltype:
                points.append((barcode, barcode_to_celltype[barcode], float(x), float(y)))

# Dictionary: cell type → x/y arrays
celltype_points = {}

# Arrays for all points
x_values = []
y_values = []
barcodes = []

for barcode, celltype, x, y in points:
    # Initialize if not seen before
    celltype_points.setdefault(celltype, {'x': [], 'y': []})

    # Append coordinates
    celltype_points[celltype]['x'].append(x)
    celltype_points[celltype]['y'].append(y)

    # Global lists
    x_values.append(x)
    y_values.append(y)
    barcodes.append(barcode)

# Convert to numpy arrays for vectorized operations
x_values = np.array(x_values)
y_values = np.array(y_values)

for celltype in celltype_points:
    celltype_points[celltype]['x'] = np.array(celltype_points[celltype]['x'])
    celltype_points[celltype]['y'] = np.array(celltype_points[celltype]['y'])


# CONSTANTS
POINTS_PER_INCH = 72.0      # matplotlib uses points (1 inch = 72 points)
DENSITY_SCALE = 2           # controls neighborhood size (empirical tuning)

MARKER_SIZE = 4             # visual size of markers
EDGE_WIDTH = 0.1            # thickness of marker borders

# Use that normalized value as input into a 0-100 "plasma" colormap as we have used in assignment 1.
COLOR_MAX = 100

def round_limits(min_val, max_val, step=10):
    lower = np.floor(min_val / step) * step
    upper = np.ceil(max_val / step) * step
    return lower, upper

x_limits = round_limits(np.min(x_values), np.max(x_values))
y_limits = round_limits(np.min(y_values), np.max(y_values))

# Assigment Week 2 colors:
# The color used for plotting the blue-ish points has RGB code (88/255,85/255,120/255)
blue_color = (88 / 255, 85 / 255, 120 / 255)

# The color used in the gray histogram is what you get using the string 'grey'
histogram_color =  (180/255, 180/255, 180/255)

# The color used in the green histogram has RGB code (120/255,172/255,145/255)
histogram_green = (120 / 255, 172 / 255, 145 / 255)

# Map cell types → colors
celltype_colors = {
    'tCell': histogram_green,
    'monocyte': histogram_color,
    'bCell': blue_color
}

# The cell type panel
draw_order = ['tCell', 'monocyte', 'bCell']
for celltype in draw_order:

    # Scatter plot (using plot with markers only)
    xs = celltype_points[celltype]['x']
    ys = celltype_points[celltype]['y']

    panel1.plot(xs, ys,
                linestyle='None',
                marker='o',
                markersize=MARKER_SIZE,
                markeredgewidth=EDGE_WIDTH,
                markerfacecolor=celltype_colors[celltype],
                markeredgecolor='black')

    # Label each cluster at its median position
    txt = panel1.text(np.median(xs), np.median(ys), celltype, ha='center', va='center')

    # Add white outline so text is readable over points
    txt.set_path_effects([
        path_effects.Stroke(linewidth=1, foreground='white'),
        path_effects.Normal()
    ])

# Create a smooth color gradient from 5 anchor colors using linear interpolation.
def make_plasma_palette(plasma1, plasma2, plasma3, plasma4, plasma5):
    color_array = np.array([plasma1, plasma2, plasma3, plasma4, plasma5], dtype=float)
    x_old = np.linspace(0, 1, len(color_array))
    x_new = np.linspace(0, 1, COLOR_MAX + 1) # total number of color levels (0–100 → 101)
    red = np.interp(x_new, x_old, color_array[:, 0])
    green = np.interp(x_new, x_old, color_array[:, 1])
    blue = np.interp(x_new, x_old, color_array[:, 2])
    return list(zip(red, green, blue))

# Points are drawn in sorted order so lower values appear underneath.
def plot_colored_points(panel, x_values, y_values, values, colors, edgecolor):
    order = np.argsort(values)

    for level in np.unique(values[order]):
        mask = values[order] == level

        panel.plot(x_values[order][mask],
                   y_values[order][mask],
                   linestyle='None',
                   marker='o',
                   markersize=MARKER_SIZE,
                   markeredgewidth=EDGE_WIDTH,
                   markerfacecolor=colors[int(level)],
                   markeredgecolor=edgecolor)

# Draw custom vertical colorbar using rectangles.
def draw_colorbar(panel, colors, bottom_label, top_label):
    panel.set_xlim(0, 1)
    panel.set_ylim(0, len(colors))
    panel.set_xticks([])
    panel.set_yticks([0, len(colors)])
    panel.set_yticklabels([bottom_label, top_label])
    panel.yaxis.tick_right()

    for i, color in enumerate(colors):
        rectangle = mplpatches.Rectangle((0, i), 1, 1,facecolor=color)
        panel.add_patch(rectangle)

if not bme263Style:
    # Define plasma color anchors
    plasma1 = (68/255, 1/255, 84/255)
    plasma2 = (59/255, 82/255, 139/255)
    plasma3 = (33/255, 145/255, 140/255)
    plasma4 = (94/255, 201/255, 98/255)
    plasma5 = (253/255, 231/255, 37/255)

    plasma_colors = make_plasma_palette(plasma1, plasma2, plasma3, plasma4, plasma5) # 101 colors from 5

    # Convert coordinates to inches → required for correct density radius
    x_in = (x_values - x_limits[0]) / (x_limits[1] - x_limits[0]) * panelWidth
    y_in = (y_values - y_limits[0]) / (y_limits[1] - y_limits[0]) * panelHeight

    # Neighborhood radius used for density counting.
    # Larger DENSITY_SCALE -> more neighbors counted -> different colors.
    threshold = (MARKER_SIZE / POINTS_PER_INCH) * DENSITY_SCALE
    threshold2 = threshold ** 2 # use squared distance for efficiency

    counts = np.zeros(len(x_values), dtype=int)

    # Compute pairwise distances in chunks (memory-efficient, avoids huge memory usage)
    chunk_size = 400
    for start in range(0, len(x_values), chunk_size):
        end = min(start + chunk_size, len(x_values))
        dx = x_in[start:end, None] - x_in[None, :]
        dy = y_in[start:end, None] - y_in[None, :]
        dist2 = dx * dx + dy * dy
        counts[start:end] = np.sum(dist2 <= threshold2, axis=1) # Count neighbors within threshold

    # Once you know how many points each point is close to, use that number in the viridis heat map you made for assignment 1 
    # - no normalization needed. If the number is over 100, just set it to 100. 
    counts = np.clip(counts, 0, COLOR_MAX) # Clamp values to [0,100]

    print('from:', np.min(counts), 'to:', np.max(counts))

    # Plot density-colored points
    plot_colored_points(panel2, x_values, y_values, counts, plasma_colors, edgecolor='none')
    # Draw colorbar
    draw_colorbar(panel3, plasma_colors, 'Min', 'Max')
    # Add a label in the lower-left corner indicating this panel shows density
    panel2.text(0.032, 0.035, 'Density',  transform=panel2.transAxes, ha='left', va='bottom')
else:
    # Define plasma color anchors Assigmnet 2 colors
    plasma1 = (15 / 255, 0 / 255, 118 / 255)
    plasma2 = (87 / 255, 0 / 255, 151 / 255)
    plasma3 = (190 / 255, 48 / 255, 101 / 255)
    plasma4 = (245 / 255, 135 / 255, 48 / 255)
    plasma5 = (237 / 255, 252 / 255, 27 / 255)

    plasma_colors = make_plasma_palette(plasma1, plasma2, plasma3, plasma4, plasma5)

    # Load gene expression values and normalize
    gene_values = None
                       
    # =========================
    # LOAD DATA - BME163_Input_Data_Week3.expression.csv
    # parse the expression.csv file to collect expression values for the gene for each cell.
    # =========================
    with open(exprFile) as f: 
        header = f.readline().rstrip('\n').split(',')
        expression_barcodes = [item.strip('"') for item in header[1:]]

        # Map barcode → index
        barcode_to_index = {barcode: i for i, barcode in enumerate(expression_barcodes)}

        for line in f:
            if line.strip() == '':
                continue
            parts = line.rstrip('\n').split(',')
            gene_name = parts[0].strip('"')
            if gene_name == gene:
                raw_values = np.array([float(value) for value in parts[1:]], dtype=float)

                # The color-legend on the right is its own panel and the numbers should reflect 
                # the minimum and maximum expression values for the chose gene prior to normalization
                min_expr = float(np.min(raw_values))
                max_expr = float(np.max(raw_values))

                if max_expr == min_expr:
                    normalized = np.zeros(len(raw_values), dtype=float)
                else:
                    normalized = (raw_values - min_expr) / (max_expr - min_expr) * COLOR_MAX

                gene_values = np.array([normalized[barcode_to_index[barcode]] for barcode in barcodes], dtype=float)
                break

    if gene_values is None:
        raise ValueError(f'Gene not found in expression file: {gene}')

    # normalize the expression for each gene so the maximum value becomes 100 and the minimum value becomes 0.
    values = np.clip(np.round(gene_values).astype(int), 0, COLOR_MAX)
    
    print('from:', np.min(values), 'to:', np.max(values))

    # Plot density-colored points
    plot_colored_points(panel2, x_values, y_values, values, plasma_colors, edgecolor='black')
    # Draw colorbar
    draw_colorbar(panel3, plasma_colors, f'{min_expr:.1f}', f'{max_expr:.2f}')
    # The gene name should be plotted in the bottom left color
    panel2.text(0.032, 0.035, gene,  transform=panel2.transAxes, ha='left', va='bottom')

def make_ticks(limits, step=20):
    start = np.ceil(limits[0] / step) * step
    end   = np.floor(limits[1] / step) * step
    return np.arange(start, end + step, step)

xticks = make_ticks(x_limits, step=20)
yticks = make_ticks(y_limits, step=20)

# FINAL FORMATTING
for panel in [panel1, panel2]:
    panel.set(
        xlim=x_limits,
        ylim=y_limits,
        xlabel='tSNE 2',
        ylabel='tSNE 1',
    )

    panel.set_xticks(xticks)
    panel.set_yticks(yticks)

# Slight manual shift to center panels visually
# shift_x = 0.05
# shift_y = 0.1

# for panel in [panel1, panel2, panel3]:
#    pos = panel.get_position()
#    panel.set_position([
#        pos.x0 + shift_x,
#        pos.y0 + shift_y,
#        pos.width,
#        pos.height
#    ])

# Save the figure
plt.savefig(outFile) # savefig.dpi comes from the BME163 style sheet
#plt.savefig(outFile, dpi=600)

# Close figure to free memory
plt.close()