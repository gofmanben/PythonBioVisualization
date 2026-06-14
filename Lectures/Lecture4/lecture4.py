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
parser.add_argument('--outFile','-o' ,type=str,action='store',default='lecture4.png',help='output file')
parser.add_argument('--markerSize','-m' ,type=str,action='store',default='3',help='marker size')
parser.add_argument('--inputFile','-i' ,type=str,action='store',default='BME163_Input_Data_5.psl',help='input file')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile

inFile=args.inputFile

# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
figureWidth  = 5
figureHeight = 8

# Create the figure
plt.figure(figsize=(figureWidth,figureHeight))

# print(mpl.get_configdir())

plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panel1Left   = 1
panel2Left   = 1
panel1Bottom = 1
panel1Width  = 2
panel1Height = 2
panel2Width  = 2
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


# Read in some data

test_file = open('test.tsv', 'w')

x_data = []
for line in open(inFile):
    record = line.strip().split('\t')
    x_data.append(float(record[10]))

    test_file.write(f'{record[9].split("-")[0]}\t{record[10]}\n')

x_data = np.array(x_data)
x_data = np.log2(x_data+1)

# Lets generate some data
# x_data = np.array(np.random.normal(mean, stdev, num_points))
y_data = np.array(np.random.normal(mean, stdev, len(x_data)))

xmin = min(x_data)
xmax = max(x_data)
ymin = min(y_data)
ymax = max(y_data)

panel2.plot(  x_data 
            , y_data 
            , marker='o' 
            , markeredgewidth=0 
            , markerfacecolor='black' 
            , linewidth=0 
           ) 

num_bins = 50

bin_ticks = np.array(np.linspace(xmin, xmax, num_bins))
x_counts, bin_ticks = np.histogram(x_data, bin_ticks)

print(x_counts)
print(bin_ticks)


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
panel2.set_xlim(xmin,xmax*1.05)
panel2.set_ylim(ymin,ymax*1.05)

panel1.set_xlim(xmin, xmax*1.05)
panel1.set_ylim(0, max(x_counts)*1.05)

# save the figure
plt.savefig(outFile, dpi=600)


