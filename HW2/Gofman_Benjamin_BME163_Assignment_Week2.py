# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np

# Import the library
import argparse

# Create a parser
parser = argparse.ArgumentParser()

# Add an argument to detect from the command line.
# The name after the “dash-dash” specifies the variable name to access
parser.add_argument('--inputFile', '-i', type=str, action='store', help='input file', default='BME163_Input_Data_1.txt')
parser.add_argument('--outFile', '-o', type=str, action='store', help='output file', default='Gofman_Benjamin_BME163_Assignment_Week2.png')
parser.add_argument('--bme263', '-b', type=bool, action='store', help='output BME263 style', default=False)

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
inFile = args.inputFile
outFile = args.outFile
bme263Style = args.bme263

# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
# Figure dimensions: 3'' wide and 3'' high.
figureWidth = 3
figureHeight = 3

# Create the figure
figure = plt.figure(figsize=(figureWidth, figureHeight))

# Remember to use 'BME163' as your style sheet. Do not use an absolute path.
plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
mainLeft = 0.7
mainBottom = 0.3
# Main Panel: 1.5'' wide and 1.5'' high.
mainWidth = 1.5
mainHeight = 1.5

leftLeft = 0.38
leftBottom = 0.3
# Left Panel: 0.25'' wide and 1.5'' high.
leftWidth = 0.25
leftHeight = 1.5

topLeft = 0.7
topBottom = 1.87
# Top Panels: 1.5'' wide and 0.25'' high.
topWidth = 1.5
topHeight = 0.25

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel_main = plt.axes([mainLeft / figureWidth, mainBottom / figureHeight,
                        mainWidth / figureWidth, mainHeight / figureHeight])

panel_left = plt.axes([leftLeft / figureWidth, leftBottom / figureHeight,
                        leftWidth / figureWidth, leftHeight / figureHeight])

panel_top = plt.axes([topLeft / figureWidth, topBottom / figureHeight,
                        topWidth / figureWidth, topHeight / figureHeight])

# Read data from file (column 2 = x values, column 3 = y values)
data = np.loadtxt(inFile, delimiter='\t', dtype=str)

# Apply log transformation:
# x' = log2(x + 1)
# y' = log2(y + 1)
x_values = np.log2(data[:, 1].astype(float) + 1)
y_values = np.log2(data[:, 2].astype(float) + 1)

# The color used for plotting the blue-ish points has RGB code (88/255,85/255,120/255)
blue_color = (88 / 255, 85 / 255, 120 / 255)

# The color used in the gray histogram is what you get using the string 'grey'
histogram_color = 'grey'

# The color used in the green histogram has RGB code (120/255,172/255,145/255)
histogram_green = (120 / 255, 172 / 255, 145 / 255)

# Build histograms for x and y and apply log2(count + 1) transformation
bins = np.arange(0, 15.5, 0.5)
x_hist, _ = np.histogram(x_values, bins=bins)
y_hist, _ = np.histogram(y_values, bins=bins)
x_hist = np.log2(x_hist + 1)
y_hist = np.log2(y_hist + 1)

# Top histogram
for index, height in enumerate(x_hist):
    rectangle = mplpatches.Rectangle((bins[index], 0),
                                     0.5,
                                     height,
                                     facecolor=histogram_green,
                                     edgecolor='black',
                                     linewidth=0.25)
    panel_top.add_patch(rectangle)

# Left histogram
for index, width in enumerate(y_hist):
    rectangle = mplpatches.Rectangle((0, bins[index]),
                                     width,
                                     0.5,
                                     facecolor=histogram_color,
                                     edgecolor='black',
                                     linewidth=0.25)
    panel_left.add_patch(rectangle)

# Format main panel (hide ticks matching template)
panel_main.set_xlim(0, 15)
panel_main.set_ylim(0, 15)
panel_main.set_xticks([0, 5, 10, 15])
panel_main.set_yticks([])

# Format top panel (green histogram)
panel_top.set_xlim(0, 15)
panel_top.set_ylim(0, 20)
panel_top.set_xticks([])
panel_top.set_yticks([0, 20])

# Format left panel (grey histogram)
panel_left.set_xlim(5, 0)
panel_left.set_ylim(0, 15)
panel_left.set_xticks([20, 0])
panel_left.set_yticks([0, 5, 10, 15])

if not bme263Style:
    # The plot() function takes in a list of x-values and a separate list of
    # y-values. Need to make sure they're the same length.
    panel_main.plot(x_values, y_values,
                        linestyle='None',
                        marker='o',
                        markersize=3,
                        markeredgewidth=0,
                        color=blue_color,
                        alpha=0.15,
                        rasterized=True)
else: # If BME263 mode is enabled, compute point density (overlap) and assign colors using a plasma colormap
    
    # The five colors used to make the 2000-step plasma map
    plasmaStep = 2000

    # have the following RGB codes:
    plasma1 = (15 / 255, 0 / 255, 118 / 255)
    plasma2 = (87 / 255, 0 / 255, 151 / 255)
    plasma3 = (190 / 255, 48 / 255, 101 / 255)
    plasma4 = (245 / 255, 135 / 255, 48 / 255)
    plasma5 = (237 / 255, 252 / 255, 27 / 255)

    color_array = np.array([plasma1, plasma2, plasma3, plasma4, plasma5], dtype=float)
    x_old = np.linspace(0, 1, len(color_array))
    x_new = np.linspace(0, 1, plasmaStep + 1)

    red = np.interp(x_new, x_old, color_array[:, 0])
    green = np.interp(x_new, x_old, color_array[:, 1])
    blue = np.interp(x_new, x_old, color_array[:, 2])

    plasma_colors = list(zip(red, green, blue))

    # Variables for dimensions and placement of panels (also in inches)
    rightLeft = 2.3
    rightBottom = 0.3
    rightWidth = 0.1
    rightHeight = 1.5

    panel_right = plt.axes([rightLeft / figureWidth, rightBottom / figureHeight,
                            rightWidth / figureWidth, rightHeight / figureHeight])

    # Color bar built from rectangles
    step_height = plasmaStep / (plasmaStep + 1)
    for value in range(plasmaStep + 1):
        rectangle = mplpatches.Rectangle((0, value * step_height),
                                         1,
                                         step_height,
                                         facecolor=plasma_colors[value],
                                         edgecolor='none')
        panel_right.add_patch(rectangle)

    # Format color bar (right panel)
    panel_right.set_xlim(0, 1)
    panel_right.set_ylim(0, plasmaStep)
    panel_right.set_xticks([])
    panel_right.set_yticks([0, plasmaStep])
    panel_right.set_yticklabels(['0', f'>{plasmaStep}'])
    panel_right.yaxis.tick_right()
    panel_right.tick_params(axis='y')

    # Convert data into pixel space and compute overlap between points
    # based on marker size (3 points)
    panel_pixels = 900
    radius_pixels = 13

    x_pixels = np.floor((x_values / 15.0) * panel_pixels).astype(int)
    y_pixels = np.floor((y_values / 15.0) * panel_pixels).astype(int)

    x_pixels = np.clip(x_pixels, 0, panel_pixels - 1)
    y_pixels = np.clip(y_pixels, 0, panel_pixels - 1)

    image = np.zeros((panel_pixels, panel_pixels), dtype=int)
    np.add.at(image, (y_pixels, x_pixels), 1)

    integral = image.cumsum(axis=0).cumsum(axis=1)

    overlap_counts = np.zeros(len(x_values), dtype=int)

    # Compute number of neighboring points within marker-sized region
    # using an integral image for efficiency
    for i, (xp, yp) in enumerate(zip(x_pixels, y_pixels)):
        x0 = max(0, xp - radius_pixels)
        x1 = min(panel_pixels - 1, xp + radius_pixels)
        y0 = max(0, yp - radius_pixels)
        y1 = min(panel_pixels - 1, yp + radius_pixels)

        total = integral[y1, x1]
        if x0 > 0:
            total -= integral[y1, x0 - 1]
        if y0 > 0:
            total -= integral[y0 - 1, x1]
        if x0 > 0 and y0 > 0:
            total += integral[y0 - 1, x0 - 1]

        overlap_counts[i] = total

    overlap_counts = np.clip(overlap_counts, 0, plasmaStep)

    # Sort points by overlap so low-density points are drawn first
    sort_order = np.argsort(overlap_counts)
    x_values = x_values[sort_order]
    y_values = y_values[sort_order]
    overlap_counts = overlap_counts[sort_order]

    unique_counts = np.unique(overlap_counts)

    # Plot points:
    for count in unique_counts:
        mask = overlap_counts == count

        panel_main.plot(x_values[mask], y_values[mask],
                        linestyle='None',
                        marker='o',
                        markersize=3,
                        markeredgewidth=0,
                        color=plasma_colors[int(count)],
                        alpha=0.15,
                        rasterized=True)

# Save the figure
plt.savefig(outFile) # savefig.dpi comes from the BME163 style sheet
#plt.savefig(outFile, dpi=600)

plt.close()