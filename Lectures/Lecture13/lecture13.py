# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np

# Import the library
import argparse

# Commenting out the code I don't provide.
import sys; sys.path.append('..') # Shared secret_code.py
from secret_code import *

def myBoxplot(panel, data, xpos, width):
    [perc25,median,perc75] = np.percentile(data,[25,50,75])
    # print(perc25,median,perc75)
    iqr = perc75 - perc25
    xleft = xpos - width/2
    xright = xpos + width/2
    rectangle = mplpatches.Rectangle([xleft,perc25],width,iqr,facecolor='white', edgecolor='black')
    panel.add_patch(rectangle)

    # Plot the median line
    panel.plot([xleft,xright], [median,median], color='pink')

    hi_bound = perc75 + iqr*1.5
    lo_bound = perc25 - iqr*1.5

    # print(hi_bound)
    # print(lo_bound)

    closest_lo = None
    closest_hi = None

    closest_lo_dist = None
    closest_hi_dist = None

    outliers = []
    for value in data:

        # See if this value is the closest to the high boundary *so* *far*
        dist = hi_bound - value
        if dist < 0:
            outliers.append(value)
        else:
            if closest_hi_dist is None or dist < closest_hi_dist:
                closest_hi_dist = dist
                closest_hi = value

        # See if this value is the closest to the low boundary *so* *far*
        dist = value - lo_bound
        if dist < 0:
            outliers.append(value)
        else:
            if closest_lo_dist is None or dist < closest_lo_dist:
                closest_lo_dist = dist
                closest_lo = value

    # Draw the upper whisker
    # vertical line:
    panel.plot([xpos,xpos],[perc75,closest_hi], color='black')
    panel.plot([xpos,xpos],[perc25,closest_lo], color='black')
    panel.plot([xpos-width/4,xpos+width/4],[closest_hi,closest_hi], color='black')


    # Plot the outliers:
    if len(outliers)>0:
        panel.plot([xpos]*len(outliers), outliers, marker='o', markersize=msize, color='purple', linewidth=0)


# Create a parser
parser = argparse.ArgumentParser()

# Add an argument to detect from the command line.
# The name after the “dash-dash” specifies the variable name to access
parser.add_argument('--outFile','-o' ,type=str,action='store',help='output file')
parser.add_argument('--posFile','-p' ,type=str,action='store',default='../BME163_Input_Data_Week3.position.tsv',help='positions file')
parser.add_argument('--celltypeFile','-c' ,type=str,action='store',default='../BME163_Input_Data_Week3.celltype.tsv',help='positions file')
parser.add_argument('--markerSize','-m' ,type=str,action='store',default='3',help='marker size')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile
posFile=args.posFile
celltypeFile=args.celltypeFile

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
panelWidth  = 5
panelHeight = 2
panel2Left   = 1
panel2Bottom = 5

# Marker size
msize = int(args.markerSize)

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel1=plt.axes([panel1Left/figureWidth,panel1Bottom/figureHeight,
                 panelWidth/figureWidth,panelHeight/figureHeight])

panel2=plt.axes([panel2Left/figureWidth,panel2Bottom/figureHeight,
                 panelWidth/figureWidth,panelHeight/figureHeight])



# Lets generate some data
# x_data = np.array(np.random.normal(mean, stdev, num_points))
y1_data = np.random.normal(50, 10, 400)

y2_data = np.random.normal(75, 10, 200)
y3_data = np.random.normal(25, 10, 200)
y4_data = np.concatenate([y2_data,y3_data],axis=None)

for panel,y_data in [[panel2,y1_data],[panel1,y4_data]]:

    panel.plot(  [1]*len(y_data)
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
        panel.text(3,stat_val, stat_name, ha='center', va='center')


    for label,xpos in [['data', 1],['jitter',3],['bar',5],['box',7],['violin',9],['swarm',11]]:
        panel.text(xpos,150, label, ha='center', va='top')


    # Jitterplot
    x_jitter = np.random.random(len(y_data))

    panel.plot(  2.5+x_jitter
                , y_data
                , markersize=msize
                , marker='o'
                , markeredgewidth=0
                , markerfacecolor='pink'
                , alpha=0.5
                , linewidth=0
               )


    # Bar
    panel.bar(5,np.mean(y_data),yerr=np.std(y_data))


    # Boxplots
    panel.boxplot([y_data], positions=[3], widths=[0.5], zorder=10)

    myBoxplot(panel,y_data,7, 0.5)

    # Violin plot
    vp = panel.violinplot([y_data], positions=[9], widths=[0.5])

    # Change the color of the "bodies"
    for body in vp['bodies']:
        body.set(facecolor='grey',linewidth=0)

    # Get rid of the lines
    for lines in ['cbars','cmaxes','cmins']:
        vp[lines].set(linewidth=0)

    # Swarm plot
    # swarm_points = secret_swarmplot(fig, panel2, y_data, space=2, point_size=msize, divisions=1)
    # for x,y in swarm_points:
    #     panel.plot(x+11, y, markersize=msize, marker='o', color='black', linewidth=0, alpha=0.5)

    panel.set_xlabel('x axis')
    panel.set_ylabel('y axis')

    # Adjust panel 1's dimensions
    panel.set_xlim(0,13)
    panel.set_ylim(-30,150)

    # Create a swarm plot inline code
    span = 2
    xPos = 11
    panelXmin,panelXmax = panel.get_xlim()
    panelXrange = panelXmax - panelXmin
    panelYmin,panelYmax = panel.get_ylim()
    panelYrange = panelYmax - panelYmin
    collisionDistInches = msize / 72 / 2
    increment = collisionDistInches / 5 / panelWidth * panelXrange # data points

    # Create the allowed x-positions:
    allowedXpos = []
    for shift in np.arange(0,span,increment):
        allowedXpos.append(xPos + shift)

    # Loop over our data points and plot if they dont overlap with what's already plotted
    plottedPoints = []

    for y1 in y_data:

        compare_list = []
        plotted = False
        for x2,y2 in plottedPoints:
            ydist = abs(y2-y1) / panelYrange * panelHeight
            # Had this backward ('>') during lecture 5/12/26:
            if ydist < collisionDistInches:
                compare_list.append([x2,y2])

        if len(compare_list) == 0:
            plottedPoints.append((xPos,y1))
            plotted = True

        else:
            for x1 in allowedXpos:
                minDistInches = None
                # for x2,y2 in plottedPoints:
                for x2,y2 in compare_list:
                    xDistInches = (x2-x1) / panelXrange * panelWidth
                    yDistInches = (y2-y1) / panelYrange * panelHeight
                    distInches  = (xDistInches**2 + yDistInches**2)**0.5

                    if minDistInches is None or distInches < minDistInches:
                        minDistInches = distInches

                if minDistInches > collisionDistInches:
                    plottedPoints.append([x1,y1])
                    plotted = True
                    break
        if not plotted:
            break

    for x,y in plottedPoints:
        panel.plot(x,y, marker='o', markeredgewidth=0, linewidth=0, markersize=msize, color='black')

    # Hisgtogram sideways: Revisit the histogram
    # Plot the histogram on its side going left to right
    # Adapt lecture4.py histogram code.
    num_bins = 20
    bin_ticks = np.array(np.linspace(ymin, ymax, num_bins))
    y_counts, bin_ticks = np.histogram(y_data, bin_ticks)
    xPos = 15
    for i in range(0, len(y_counts)):
        rectLeft    = xPos
        rectBottom  = bin_ticks[i]
        rectHeight  = bin_ticks[i+1] - bin_ticks[i]
        rectWidth   = y_counts[i] / max(y_counts)
        # Create a rectangle
        rectangle=mplpatches.Rectangle((rectLeft,rectBottom),rectWidth,rectHeight
                                        , color='pink'
                                        , zorder=50
                                       )
        # Put it in panel
        panel.add_patch(rectangle)

barcode2celltype = {}
# Read in barcode to celltype associations
with open(celltypeFile) as f:
    first_line = f.readline()
    for line in f:
        cell_num,celltype,barcode = line.strip().split('\t')
        barcode2celltype[barcode] = celltype

# Read in positions of the cells
for line in open(posFile):
    barcode,xval,yval = line.strip().split('\t')
    celltype = barcode2celltype[barcode]
    # print(barcode,celltype,xval,yval)


# save the figure
plt.savefig(outFile, dpi=600)


