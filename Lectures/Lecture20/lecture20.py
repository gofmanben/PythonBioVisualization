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

plt.style.use('BME163')

figureHeight=6

figureWidth=5

fig_1 = plt.figure(figsize=(figureWidth,figureHeight))

panel0 = plt.axes([0.1/figureWidth, 0.1/figureHeight , 4/figureWidth , 0.4/figureHeight],frameon=True)
panel1 = plt.axes([0.1/figureWidth, 0.5/figureHeight , 4/figureWidth , 1.5/figureHeight],frameon=True)
panel2 = plt.axes([0.1/figureWidth, 2.2/figureHeight , 4/figureWidth , 1.5/figureHeight],frameon=True)
panel3 = plt.axes([0.1/figureWidth, 3.9/figureHeight , 4/figureWidth , 1.5/figureHeight],frameon=True)

psl1Reads = []
psl2Reads = []
gtfAnnotations = []

for genomeThings,fileName,panel in [[psl1Reads,pslFile1,panel2], \
                                      [psl2Reads,pslFile2,panel1], \
                                      [gtfAnnotations,gtfFile,panel3]] :

    sortByEnds = False

    if fileName is not None and fileName.endswith('psl'):
        print('Reading from PSL file',fileName)
        genomeThings = parsePslFile(fileName)
        if fileName == pslFile1:
            sortByEnds = True
    elif fileName is not None and fileName.endswith('gtf'):
        print('Reading from GTF file',fileName)
        genomeThings = parseGtfFile(fileName)

    print('Read',len(genomeThings),'from file(s)')

    genomeThings = filterToWindow(genomeThings,windowChrom,windowStart,windowEnd)

    print('Window contains',len(genomeThings),'things')

    plotGenomeThings(genomeThings,panel, windowChrom, windowStart, windowEnd, typeDict, sortByEnds)

    if fileName is not None and fileName == pslFile2:
        plotCounts(genomeThings,panel0,windowStart,windowEnd)

# save the figure
plt.savefig(outFile, dpi=2400)


