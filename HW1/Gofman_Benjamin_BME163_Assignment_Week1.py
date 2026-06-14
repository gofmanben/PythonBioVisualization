# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np

# print(mpl.get_configdir())

# - Figure size: 5'' wide and 2'' high.
figureWidth  = 5
figureHeight = 2

# constants
panel1XMax = 101
panel1YMid = 100
panel1YMax = 200
nAngles    = 360

# Create the figure
plt.figure(figsize=(figureWidth,figureHeight))

plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panel1Left   = 0.2
panel1Bottom = 0.2
# - Left panel: 2'' wide and 1'' high.
panel1Width  = 2.0
panel1Height = 1.0

panel2Left   = 2.4
panel2Bottom = 0.2
# - Right panel: 1'' wide and 1'' high.
panel2Width  = 1.0
panel2Height = 1.0

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel1 = plt.axes([panel1Left/figureWidth,
                    panel1Bottom/figureHeight,
                    panel1Width/figureWidth,
                    panel1Height/figureHeight])

panel2 = plt.axes([panel2Left/figureWidth,
                    panel2Bottom/figureHeight,
                    panel2Width/figureWidth,
                    panel2Height/figureHeight])

# Heatmaps:
viridis5 = (253/255, 231/255,  37/255)
viridis4 = ( 94/255, 201/255,  98/255)
viridis3 = ( 33/255, 145/255, 140/255)
viridis2 = ( 59/255,  82/255, 139/255)
viridis1 = ( 68/255,   1/255,  84/255)

plasma5  = (237/255, 252/255,  27/255)
plasma4  = (245/255, 135/255,  48/255)
plasma3  = (190/255,  48/255, 101/255)
plasma2  = ( 87/255,   0/255, 151/255)
plasma1  = ( 15/255,   0/255, 118/255)

# Circle:
RB1  = (225/255,  13/255,  50/255)
RB3  = (239/255,  99/255,  59/255)
RB4  = (244/255, 138/255,  30/255)
RB5  = (248/255, 177/255,  61/255)
RB6  = (143/255, 138/255,  86/255)
RB7  = ( 32/255, 100/255, 113/255)
RB8  = ( 42/255,  88/255, 132/255)
RB10 = ( 84/255,  60/255, 135/255)
RB11 = (110/255,  57/255, 115/255)
RB12 = (155/255,  42/255,  90/255)

def interpolateColors(colorList, n):
    colors = []
    segments = len(colorList) - 1

    for i in range(n):
        position = i / (n - 1)
        segment = min(int(position * segments), segments - 1)
        localPosition = (position - segment / segments) * segments

        c1 = np.array(colorList[segment])
        c2 = np.array(colorList[segment + 1])

        color = c1 + (c2 - c1) * localPosition
        colors.append(color)

    return colors

# Make smooth color lists
viridisColors = interpolateColors([viridis1,viridis2,viridis3,viridis4,viridis5],panel1XMax)
plasmaColors  = interpolateColors([plasma1,plasma2,plasma3,plasma4,plasma5],panel1XMax)
ringColors    = interpolateColors([RB1,RB3,RB4,RB5,RB6,RB7,RB8,RB10,RB11,RB12,RB1],nAngles + 1)

# -----------------------------
# Left panel: top heatmap block
# -----------------------------
for i in range(panel1XMax):
    rectangle = mplpatches.Rectangle((i,panel1YMid),2,panel1YMid,
                                        facecolor=viridisColors[i],
                                        edgecolor='none',
                                        zorder=2)
    panel1.add_patch(rectangle)

# --------------------------------
# Left panel: middle heatmap block
# --------------------------------
panel1.plot([0,panel1XMax], [panel1YMid,panel1YMid],
            color='black',
            linewidth=1,
            zorder=100)

# --------------------------------
# Left panel: bottom diagonal strip
# --------------------------------
for i in range(panel1XMax):
    x1 = i
    x2 = i + 1

    y1 = (panel1YMid / panel1XMax) * x1
    y2 = (panel1YMid / panel1XMax) * x2

    panel1.plot(
        [x1, x2],
        [y1, y2],
        color=plasmaColors[i],
        linewidth=4,
        solid_capstyle='butt',
        zorder=1
    )

# -----------------------
# Right panel: color ring
# -----------------------
for angle in range(nAngles):
    wedge = mplpatches.Wedge(
        (0, 0),
        1.11,              # outer radius
        angle,
        angle + 5,
        width=0.22,        # ring thickness
        facecolor=ringColors[angle],
        edgecolor='none',
        linewidth=0
    )
    panel2.add_patch(wedge)

# Panel formatting
panel1.set_xlim(0,panel1XMax)
panel1.set_ylim(0,panel1YMax)
panel1.set_xticks([])
panel1.set_yticks([])

panel2.set_xlim(-2,2)
panel2.set_ylim(-2,2)
panel2.set_xticks([])
panel2.set_yticks([])

# Save the figure
plt.savefig('Gofman_Benjamin_BME163_Assignment_Week1.png') # savefig.dpi comes from the BME163 style sheet
#plt.savefig('assignment1.png', dpi=600)

plt.close()