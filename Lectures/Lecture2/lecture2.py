# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np

# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
figureWidth  = 5
figureHeight = 5

# Create the figure
plt.figure(figsize=(figureWidth,figureHeight))

plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panel1Left   = 1
panel2Left   = 3
panel1Bottom = 1
panel1Width  = 1
panel1Height = 1

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel1=plt.axes([panel1Left/figureWidth,panel1Bottom/figureHeight,
                 panel1Width/figureWidth,panel1Height/figureHeight])

panel2=plt.axes([panel2Left/figureWidth,panel1Bottom/figureHeight,
                 panel1Width/figureWidth,panel1Height/figureHeight])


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
begColor = [0.8, 0.8, 0.8]
endColor = [0.3, 0, 0.8]

# Lets make some NumPy arrays to hold the values
# we want to step through for each component of
# the colormap vector we are building.
R = np.linspace(begColor[0],endColor[0],101)
G = np.linspace(begColor[1],endColor[1],101)
B = np.linspace(begColor[2],endColor[2],101)

print(G)

# Make a stack of 101 rectangles. All have their
# left side at x-position 2. Their y-position
# will be set to the index and each will be 1 high.
# This will build the rectangles upward on top of each other.
for i in range(0,101,1) :
    rectangle=mplpatches.Rectangle((2,i),4,1,color=[R[i],G[i],B[i]])
    panel2.add_patch(rectangle)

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
panel2.set_ylim(0,111)

# save the figure
plt.savefig('lecture2.png', dpi=1200)


