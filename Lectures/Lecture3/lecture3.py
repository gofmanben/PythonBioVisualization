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
parser.add_argument('--outFile','-o' ,type=str,action='store',default='lecture3.png',help='output file')
parser.add_argument('--markerSize','-m' ,type=str,action='store',default='15',help='marker size')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile


# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
figureWidth  = 5
figureHeight = 5

# Create the figure
plt.figure(figsize=(figureWidth,figureHeight))

# print(mpl.get_configdir())

plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panel1Left   = 1
panel2Left   = 3
panel1Bottom = 1
panel1Width  = 1
panel1Height = 1
panel2Width  = 2
panel2Height = 2

# Marker size
msize = int(args.markerSize)
xlim  = 20
ylim  = 20

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel1=plt.axes([panel1Left/figureWidth,panel1Bottom/figureHeight,
                 panel1Width/figureWidth,panel1Height/figureHeight])

panel2=plt.axes([panel2Left/figureWidth,panel1Bottom/figureHeight,
                 panel2Width/figureWidth,panel2Height/figureHeight])


# Plot some points/lines:
x_values = [1,3,5]
y_values = [1,9,3]

# The plot() function takes in a list of x-values and a separate list of
# y-values. Need to make sure they're the same length.
panel1.plot(  x_values
            , y_values
            , marker='o'
            , markeredgewidth=0
            , markerfacecolor=(0,1,0)
            , linewidth=1
            , linestyle='--'
           )


# Plot rectangles
rectLeft   = 2
rectBottom = 2
rectWidth  = 3
rectHeight = 4

# Create a rectangle
rectangle1=mplpatches.Rectangle((rectLeft,rectBottom),rectWidth,rectHeight
                                , color='pink'
                                , zorder=50
                               )
# Put it in panel 1
panel1.add_patch(rectangle1)

# Create a translucent red rectangle on top of the first
rectangle1=mplpatches.Rectangle((rectLeft+2,rectBottom+2),rectWidth+2,rectHeight+2
                                , color='red'
                                , alpha=0.4
                                , zorder=20
                               )
panel1.add_patch(rectangle1)

# Put another rectangle in Panel 2
rectangle1=mplpatches.Rectangle((rectLeft+2,rectBottom+2),rectWidth+2,rectHeight+2,color='green')
panel2.add_patch(rectangle1)

# Lets make a beginning and end color
firstColor = [0.8, 0.8, 0.8]
secondColor = [0.3, 0, 0.8]
thirdColor = [0, 1, 0.8]

# Lets make some NumPy arrays to hold the values
# we want to step through for each component of
# the colormap vector we are building.
R1 = np.linspace(firstColor[0],secondColor[0],51)
G1 = np.linspace(firstColor[1],secondColor[1],51)
B1 = np.linspace(firstColor[2],secondColor[2],51)

R2 = np.linspace(secondColor[0],thirdColor[0],51)
G2 = np.linspace(secondColor[1],thirdColor[1],51)
B2 = np.linspace(secondColor[2],thirdColor[2],51)

R  = np.concatenate((R1[:-1],R2), axis=None)
G  = np.concatenate((G1[:-1],G2), axis=None)
B  = np.concatenate((B1[:-1],B2), axis=None)

# print(G)

# Make a colormap hold it all
colormap = []

for i in range(0,101,1) :
    colormap.append((R[i], G[i], B[i]))

# Make a stack of 101 rectangles. All have their
# left side at x-position 2. Their y-position
# will be set to the index and each will be 1 high.
# This will build the rectangles upward on top of each other.
for i in range(0,101,1) :
    rectangle=mplpatches.Rectangle((i,10),1,5,color=colormap[i])
    panel2.add_patch(rectangle)

# Two data points
point1 = [10,7]
point2 = [8,9]

panel2.plot(  (point1[0],point2[0])
            , (point1[1],point2[1])
            , marker='o'
            , markersize=msize
            , markeredgewidth=0
            , markerfacecolor='black'
            , linewidth=0
           )

x_dist = point1[0] - point2[0]
y_dist = point1[1] - point2[1]
pt_dist = (x_dist**2 + y_dist**2)**0.5

print(pt_dist)

# Calculate the distance in inches
x_inches = x_dist / xlim * panel2Width
y_inches = y_dist / ylim * panel2Height
dist_inch = (x_inches**2 + y_inches**2)**0.5

print(dist_inch)

min_dist = msize/72

overlap = False

if dist_inch < min_dist :
    overlap = True

print(overlap)

# Adjust panel 1's dimensions
panel1.set_xlim(0,10)
panel1.set_ylim(0,20)

# Set the ticks to where we want (first argument, a list) and labelled with
# what we want (second argument, also a list):
panel1.set_xticks(range(0,11,2), ['beg', '5', '11','35','49','end'],
                  rotation=90)
panel1.set_yticks([])

# Adjust panel 2's dimensions
panel2.set_xlim(0,10)

for panel in [panel1, panel2]:
    panel.set_xlim(0,15)
    panel.set_ylim(0,15)

# Adjust (again) the second panel's y-axis
# so it can fit all these little rectangles
panel2.set_xlim(0,xlim)
panel2.set_ylim(0,ylim)

# save the figure
plt.savefig(outFile, dpi=1200)


