# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np

# Import the library
import argparse

import sys; sys.path.append('..') # Shared secret_code.py

from secret_code import *

# Create a parser
parser = argparse.ArgumentParser()

# Add an argument to detect from the command line.
# The name after the “dash-dash” specifies the variable name to access
parser.add_argument('--outFile','-o' ,type=str,action='store',default='lecture5.png',help='output file')
parser.add_argument('--markerSize','-m' ,type=str,action='store',default='3',help='marker size')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile

if outFile is None:
    outFile = parser.prog.split('.')[0] + '.png'

# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
figureWidth  = 7
figureHeight = 8

# Create the figure
fig = plt.figure(figsize=(figureWidth,figureHeight))


plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panel1Left   = 1
panel1Bottom = 1
panel1Width  = 5
panel1Height = 2
panel2Left   = 1
panel2Width  = 5
panel2Height = 2
panel2Bottom = 5

# Marker size
msize = int(args.markerSize)

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel1=plt.axes([panel1Left/figureWidth,panel1Bottom/figureHeight,
                 panel1Width/figureWidth,panel1Height/figureHeight])

panel2=plt.axes([panel2Left/figureWidth,panel2Bottom/figureHeight,
                 panel2Width/figureWidth,panel2Height/figureHeight])



# Plot rectangles
rectLeft   = 2
rectBottom = 2
rectWidth  = 3
rectHeight = 4
mean = 40
stdev = 10
num_points = 10000

# Generate some data
# x_data = np.array(np.random.normal(mean, stdev, num_points))
y_data = np.random.normal(50, 10, 400)

q1 = np.percentile(y_data, 25)
q3 = np.percentile(y_data, 75)
iqr = q3 - q1
hi_cutoff = q3 + iqr*1.5
lo_cutoff = q1 - iqr*1.5

# Make a few outlier points and see what they
# do to the plotting options.
outliers = hi_cutoff + 50*np.random.random(5)

y_data = np.concatenate([y_data, outliers], axis=None)

panel2.plot(  [1]*len(y_data)
            , y_data
            , markersize=msize
            , marker='o'
            , markeredgewidth=0
            , markerfacecolor='pink'
            , alpha=0.5
            , linewidth=0
           )



# Write some labels to the plot:
ymin = np.min(y_data)
ymax = np.max(y_data)
ymed = np.median(y_data)

for stat_name,stat_val in (['min', ymin], ['max', ymax], ['med', ymed]):
    panel2.text(1,stat_val, stat_name, ha='center', va='center')

panel2.text(3,lo_cutoff, 'low', ha='center', va='center')
panel2.text(3,hi_cutoff, 'high', ha='center', va='center')


for label,xpos in [['data', 1],['jitter',3],['bar',5],['box',7],['violin',9],['swarm',11]]:
    panel2.text(xpos,150, label, ha='center', va='top')


# Jitterplot
x_jitter = np.random.random(len(y_data))

panel2.plot(  2.5+x_jitter
            , y_data
            , markersize=msize
            , marker='o'
            , markeredgewidth=0
            , markerfacecolor='pink'
            , alpha=0.5
            , linewidth=0
           )


# Bar
panel2.bar(5,np.mean(y_data),yerr=np.std(y_data))


# Boxplots
panel2.boxplot([y_data], positions=[7], widths=[0.5], zorder=10)

# Violin plot
panel2.violinplot([y_data], positions=[9], widths=[0.5])

# Swarm plot
swarm_points = secret_swarmplot(fig, panel2, y_data, space=2, point_size=msize, divisions=1)
for x,y in swarm_points:
    panel2.plot(x+11, y, markersize=msize, marker='o', color='black', linewidth=0, alpha=0.5)

# Histograms

x_data = np.log2(y_data+1)

xmin = min(x_data)
xmax = max(x_data)
ymin = min(y_data)
ymax = max(y_data)


num_bins = 50

bin_ticks = np.array(np.linspace(xmin, xmax, num_bins))
x_counts, bin_ticks = np.histogram(x_data, bin_ticks)


for i in range(0, len(x_counts)):

    rectLeft   = bin_ticks[i]
    rectBottom = 0
    rectWidth  = bin_ticks[i+1] - bin_ticks[i]
    rectHeight = x_counts[i]
    # Create a rectangle
    rectangle=mplpatches.Rectangle((rectLeft,rectBottom),rectWidth,rectHeight
                                    , color='pink'
                                    , zorder=50
                                   )
    # Put it in panel 1
    panel1.add_patch(rectangle)

# Adjust panel 1's dimensions
panel2.set_xlim(0,15)
panel2.set_ylim(0,150)

panel1.set_xlim(xmin, xmax*1.05)
panel1.set_ylim(0, max(x_counts)*1.05)

# save the figure
plt.savefig(outFile, dpi=600)


