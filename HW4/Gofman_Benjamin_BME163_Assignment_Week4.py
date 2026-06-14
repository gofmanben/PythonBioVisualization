# import our libraries
from time import time

import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np

# Import the library
import argparse

# My custom code for computing swarm offsets
from secret_code import *

# - For this assignment, there is a time limit of 3 minutes. TAs will attempt to run your code and possibly give you feedback on it. 
# - Heavy deductions will be given for code that fails to run, runs over the time limit, or needs to be significantly cleaned up or improved. 
start_time = time() # Start the timer to track execution time.

# Make subsampling reproducible
np.random.seed(0)

# Create a parser
parser = argparse.ArgumentParser()

# Add an argument to detect from the command line.
# The name after the “dash-dash” specifies the variable name to access
parser.add_argument('--outFile','-o' ,type=str,action='store',help='Output PNG file')
parser.add_argument('--identFile', '-i', type=str, default='BME163_Input_Data_Week4.ident', help='identity file')
parser.add_argument('--coverFile', '-c', type=str, default='BME163_Input_Data_Week4.cov', help='coverage file')
parser.add_argument('--qualityFile', '-q', type=str, default='BME163_Input_Data_Week4.quals', help='quality file (BME263)')
parser.add_argument('--markerSize', '-m', type=int, default=2, help='marker size (ignored for BME263)')
parser.add_argument('--bme263', '-b', action='store_true', help='BME263 extra credit mode')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile
identFile=args.identFile
coverFile=args.coverFile
qualityFile=args.qualityFile
markerSize=args.markerSize
bme263Style = args.bme263

if outFile is None:
    outFile = parser.prog.split('.')[0] + '.png'

# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
figureWidth = 6
figureHeight = 2.5

# Create the figure
fig = plt.figure(figsize=(figureWidth,figureHeight))

# Remember to use 'BME163' as your style sheet. Do not use an absolute path.
plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panelWidth  = 1.5
panelHeight = 1.5

# Convert to relative (0–1) coordinates required by matplotlib
panelWidthCenter = 4.5
panelHeightCenter = 1.5

relativePanelWidthCenter = panelWidthCenter / figureWidth
relativePanelHeightCenter = panelHeightCenter / figureHeight

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panelCenter = plt.axes([0.5 / figureWidth, 0.15, relativePanelWidthCenter, relativePanelHeightCenter])

# - You have to group the percent identities of sub-reads with a specific coverage range 
# - (see categories in the figure template: 1-3,4-6.7-9,>=10).
group_labels = ['1-3', '4-6', '7-9', '>=10']
group_xpos = [0, 1, 2, 3]

panelCenter.set_xticks(group_xpos)
panelCenter.set_xticklabels(group_labels)
panelCenter.set_xlabel('Subread Coverage')
panelCenter.set_ylabel('Identity (%)')

# set axis limits BEFORE swarm calculation
panelCenter.set_xlim(-0.5, 3.5)
panelCenter.set_ylim(75, 100)

covDict = {}
# =========================
# LOAD DATA - BME163_Input_Data_Week4.cov
# =========================
with open(coverFile, 'r') as f:
    for line in f:
        if line.strip():
            # - ".cov" file: sub-read identifiers are in the first column and sub-read coverage is in the second column
            subreadID, cov = line.strip().split()
            covDict[subreadID] = int(cov)

identDict = {} 
# =========================
# LOAD DATA - BME163_Input_Data_Week4.ident
# =========================
with open(identFile, 'r') as f:
    # The pseudocode implementation from Lectures_Week4 presentation file page 32
    for line in f:
        if line.strip():
            # - ".ident" file: sub-read identifiers are in the first column and percent identity is in the second column.
            subreadID, percIdentity = line.strip().split()
            if subreadID in covDict:
                identDict[subreadID] = float(percIdentity)

qualDict = {} 
# =========================
# LOAD DATA - BME163_Input_Data_Week4.quals
# =========================
if bme263Style:
    with open(args.qualityFile, 'r') as f:
        for line in f:
            if line.strip():
                # - ".qual" file: sub-read identifiers are in the first column and sub-read quality scores are in the second column (BME263 only)
                subreadID, qual = line.strip().split()
                qualDict[subreadID] = float(qual)

# group subread IDs by coverage range for plotting, using the same order as the figure template (1-3,4-6.7-9,>=10)
subreadIdList = [[], [], [], []]

# Make dictionary/set iteration deterministic so repeated runs match.
subreadIDs = sorted(identDict.keys())  # Sort by subread ID so repeated runs process IDs in a deterministic order.

# - You have to group the percent identities of sub-reads with a specific coverage range (see categories in the figure template: 1-3,4-6.7-9,>=10).
# - Then plot the grouped percent identities as a swarm plot for each sub-read coverage bin. 
for subreadID in subreadIDs:
    cov = covDict[subreadID]

    if 1 <= cov <= 3:
        bin_index = 0
    elif cov <= 6:
        bin_index = 1
    elif cov <= 9:
        bin_index = 2
    elif cov >= 10:
        bin_index = 3
    else:
        continue

    # Store only the subread ID. Identity and quality are rebuilt later from the dictionaries.
    subreadIdList[bin_index].append(subreadID)


if not bme263Style:
    # - You are welcome to use the swarm plot code developed in class as a starting point for creating your function. 
    # - Don't plot all the points in the file. Sub-sample them to 500 points for each swarm plot.
    max_points = 500
    point_size = markerSize # You should use markersize = 2 with the plot function
else:
    # - Plot 5000 points with markersize = 0.5. Your code will need optimizing to plot this many points within the time limit. 
    max_points = 5000
    point_size = 0.5

# - At the point size you are using and the number of points you are plotting, there might not be enough 
# - space to plot all points within +/-0.45 (data coordinates) of the center of the swarm plot.
space = 0.45


# Store coordinates of all plotted points. Each entry is (x_coords, y_coords) for BME163 or (x, y, qual) for BME263.
group_points_coords = [] 

for bin_index, subreadIDs in enumerate(subreadIdList):
    if not subreadIDs:
        continue

    # Subsample IDs first. This keeps identity and quality matched by subreadID.
    if len(subreadIDs) > max_points:
        indices = np.random.choice(len(subreadIDs), max_points, replace=False)
        subreadIDs = [subreadIDs[i] for i in indices]

    # - Then plot the grouped percent identities as a swarm plot for each sub-read coverage bin. 
    # - I.e. use the percent identity as the value plotted on the y-axis in the swarm plot.
    ids = [identDict[subreadID] for subreadID in subreadIDs]

    offsets = secret_swarmplot(
        fig,
        panelCenter,
        ids,
        space=space,
        point_size=point_size,
        divisions=1,
        optimize=True
    )

    placed = len(offsets)
    total = len(ids)

    if total - placed > 0:
        # - Once you can't plot a point, your function should stop plotting points and print the following message: 
        # - [Number] of points could not be plotted at position [position]
        print(f"{total - placed} of points could not be plotted at position {group_xpos[bin_index]}")

    x_coords = [group_xpos[bin_index] + off for off, _ in offsets] # bin center + computed offsets from swarm algorithm
    y_coords = [y for _, y in offsets]                             # percent identity values for successfully placed points

    if not bme263Style:
        group_points_coords.append((x_coords, y_coords)) # Store coordinates
    else:
        # Rebuild quality scores from the same sampled subread IDs.
        quals = [qualDict[subreadID] for subreadID in subreadIDs]

        # Match qualities to plotted y-values.
        y_qual_map = {}
        for y, q in zip(ids, quals):
            y_qual_map.setdefault(y, []).append(q)

        placed_quals = []
        for _, y in offsets:
            if y in y_qual_map and y_qual_map[y]:
                placed_quals.append(y_qual_map[y].pop(0))
            else:
                placed_quals.append(quals[-1])

        for i in range(len(x_coords)):
            group_points_coords.append((x_coords[i], y_coords[i], placed_quals[i]))


if not bme263Style:
    # - Use the plasma colormap and the following colors:
    iBlue = (44 / 255, 86 / 255, 134 / 255)
    iOrange = (230 / 255, 87 / 255, 43 / 255)
    iYellow = (248 / 255, 174 / 255, 51 / 255)
    iGreen = (32 / 255, 100 / 255, 113 / 255)
    group_colors = [iBlue, iGreen, iYellow, iOrange]

    for bin_index, (x_coords, y_coords) in enumerate(group_points_coords):
        panelCenter.plot(
            x_coords,
            y_coords,
            linestyle='None',
            marker='o',
            markersize=point_size, # - You should use markersize = 2
            markeredgewidth=0,     # - with the plot function and set markeredgewidth = 0. 
            color=group_colors[bin_index],
            rasterized=True
        )
else:
    # Homework Assignment 2: Build custom 2000-step plasma color map from 5 RGB anchor colors.
    plasmaStep = 2000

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

    x_all = [p[0] for p in group_points_coords] # Extract x-coordinates
    y_all = [p[1] for p in group_points_coords] # Extract y-coordinates
    q_all = [p[2] for p in group_points_coords] # Extract quality scores

    q_min = min(q_all) # Find minimum quality score for color scaling
    q_max = max(q_all) # Find maximum quality score for color scaling

    plasmaMinY = 8    # None - auto calculation
    plasmaMaxY = 14   # None - auto calculation

    if plasmaMinY is None:
        plasmaMinY = q_min
    if plasmaMaxY is None:
        plasmaMaxY = q_max

    q_values = np.array(q_all)
    q_norm = (q_values - plasmaMinY) / (plasmaMaxY - plasmaMinY)
    q_indices = np.clip((q_norm * plasmaStep).astype(int), 0, plasmaStep)

    # Reverse indexing so high quality is dark blue and low quality is yellow.
    q_indices = plasmaStep - q_indices
    # - Color the individual points according to their quality score as seen below.
    colors = [plasma_colors[i] for i in q_indices]

    panelCenter.scatter(
        x_all,
        y_all,
        c=colors,
        s=point_size**2, # scatter() uses marker area, so square the size to match plot() markersize
        marker='o',
        edgecolors='none',
        rasterized=True
    )

    # - Here's how to set up the panels (only BME263 needs 'panelRight')
    panelRight = plt.axes([5.1 / figureWidth, 0.15, 0.2 / figureWidth, relativePanelHeightCenter])

    # Draw manual colorbar using rectangles.
    step_height = plasmaStep / (plasmaStep + 1)
    for value in range(plasmaStep + 1):
        color_index = plasmaStep - value
        rectangle = mplpatches.Rectangle(
            (0, value * step_height),
            1,
            step_height,
            facecolor=plasma_colors[color_index], 
            edgecolor='none'
        )
        panelRight.add_patch(rectangle)

    start = int(np.ceil(plasmaMinY))
    end = int(np.floor(plasmaMaxY))
    tick_values = np.arange(start, end + 1, 1)
    tick_positions = (tick_values - plasmaMinY) / (plasmaMaxY - plasmaMinY) * plasmaStep

    panelRight.set_xlim(0, 1)
    panelRight.set_ylim(0, plasmaStep)
    panelRight.set_xticks([])
    panelRight.set_yticks(tick_positions)
    panelRight.set_yticklabels([str(t) for t in tick_values])
    panelRight.tick_params(axis='y', labelsize=8)
    panelRight.set_ylabel('Read Quality (Q)')
    panelRight.yaxis.tick_right()
    panelRight.yaxis.set_label_position("right")

# Save the figure
plt.savefig(outFile) # savefig.dpi comes from the BME163 style sheet
#plt.savefig(outFile, dpi=600)

# Close figure to free memory
plt.close()

print(f"\nThe time executed is: {time() - start_time:.4f} seconds")