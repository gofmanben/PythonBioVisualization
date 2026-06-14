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
parser.add_argument('--pslFile2','-f2' ,type=str,action='store',help='Second PSL file',default='../BME163_Input_Data_Final_2.psl')
parser.add_argument('--gtfFile','-g' ,type=str,action='store',help='GTF file',default='../gencode.vM12.annotation.gtf')
parser.add_argument('--coords','-c' ,type=str,action='store',default='chr7:45232000-45241000',help='Coordinates')
parser.add_argument('--subset','-s' ,type=int,action='store',default=None,help='Subset of PSL reads to select')
parser.add_argument('--types','-t' ,type=str,action='store',default='CDS,exon',help='block types to plot')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile
pslFile1=args.pslFile1
pslFile2=args.pslFile2
gtfFile=args.gtfFile
subset=args.subset
typeStr=args.types

typeList = typeStr.split(',')
typeDict = dict.fromkeys(typeList, True)

# Get the genome window
window = args.coords
windowChrom=window.split(':')[0]
windowStart=int(window.split(':')[1].split('-')[0])-1
windowEnd=int(window.split(':')[1].split('-')[1])

print('Region of Interest:',windowChrom,windowStart,windowEnd)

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

psl1Reads = []
psl2Reads = []
gtfAnnotations = []

if pslFile1 is not None:
    print('Reading from PSL file')
    psl1Reads = parsePslFile(pslFile1)

if pslFile2 is not None:
    print('Reading from (second) PSL file')
    psl2Reads = parsePslFile(pslFile2)

pslReads = psl1Reads + psl2Reads

print('Read',len(pslReads),'from PSL file(s)')

pslReads = filterToWindow(pslReads,windowChrom,windowStart,windowEnd)

print('Window contains',len(pslReads),'reads')

# Select a random subset of reads so we don't overwhelm our plot
# (just for demonstration purposes in class!)
if subset is not None and len(pslReads)>subset:
    np.random.shuffle(pslReads)
    pslReads = pslReads[:subset]
    print('Subsetting PSL data down to',len(pslReads),'reads in window')

if gtfFile is not None:
    print('Reading from GTF file')
    gtfAnnotations = parseGtfFile(gtfFile)

print('Read',len(gtfAnnotations),'annotations from GTF file')

gtfAnnotations = filterToWindow(gtfAnnotations,windowChrom,windowStart,windowEnd)

print('Window contains',len(gtfAnnotations),'annotations')

genomeThings = pslReads + gtfAnnotations

print('Selected ',len(genomeThings),'"genome things" to plot')

# maxLevel = assignStackingLevels(genomeThings)
# print('Reads now stacked, max level is',maxLevel)

plotGenomeThings(genomeThings,panel, windowChrom, windowStart, windowEnd, typeDict)

# save the figure
plt.savefig(outFile, dpi=2400)


