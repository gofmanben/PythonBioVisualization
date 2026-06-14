import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np

import argparse

from my_functions import *

# Create a parser
parser = argparse.ArgumentParser()

# Add an argument to detect from the command line.
# The name after the “dash-dash” specifies the variable name to access
parser.add_argument('--outFile','-o' ,type=str,action='store',help='output file')
parser.add_argument('--pslFile1','-f1' ,type=str,action='store',help='First PSL file',default='../BME163_Input_Data_Final_1.psl')
parser.add_argument('--coords','-c' ,type=str,action='store',default='chr7:45232000-45241000',help='Coordinates')
parser.add_argument('--window','-w' ,type=int,action='store',default=None,help='Window size to subset')

parser.add_argument('-g', '--gtfFile', type=str, default='../gencode.vM12.annotation.gtf',
                        help='GTF (Gene Transfer Format) file with gene/transcript annotations')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile
pslFile1=args.pslFile1
gtfFile=args.gtfFile
roiChrom=args.coords.split(':')[0]
roiStart=int(args.coords.split(':')[1].split('-')[0])
roiEnd=int(args.coords.split(':')[1].split('-')[1])
window = args.window

print('Region of Interest:',roiChrom,roiStart,roiEnd)

if outFile is None:
    outFile = parser.prog.split('.')[0] + '.png'

# Variable to track figure width and height in inches:
figureWidth  = 7
figureHeight = 4

# Create the figure
fig = plt.figure(figsize=(figureWidth,figureHeight))

plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panelLeft   = 1
panelBottom = 1
panelWidth  = 5
panelHeight = 2

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel=plt.axes([panelLeft/figureWidth,panelBottom/figureHeight,
                 panelWidth/figureWidth,panelHeight/figureHeight])

genomeThings = parsePslFile(gtfFile)

numThings = len(genomeThings)

print('Read',numThings,'from PSL file')

# Select a random subset within a window around
# a randomly selected genomeThing:
if window is not None:
    randIndex = int(np.random.random()*numThings)
    randThing = genomeThings[randIndex]
    randStart = randThing['start']
    genomeSubset = []
    for gThing in genomeThings:
        gStart = gThing['start']
        if abs(gStart-randStart) <= window/2:
            genomeSubset.append(gThing)
    genomeThings = genomeSubset
    numThings = len(genomeThings)

genomeThings = parseGtfFile(args.gtfFile)

#genomeThings = restrictToRegion(genomeThings,chrom,start,end)
genomeThings = filterToWindow(genomeThings,roiChrom,roiStart,roiEnd)

print('Selected ',numThings,'to plot')

# assignStackingLevels(genomeThings)

plotGenomeThings(genomeThings,panel,roiChrom,roiStart,roiEnd)

# plotGenomeThings(genomeThings,panel)

# save the figure
plt.savefig(outFile, dpi=600)


