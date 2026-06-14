import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np
import matplotlib.patheffects as PathEffects
from matplotlib import colormaps
import matplotlib.image as mplimg
import argparse

def plotCounts(genomeThings,panel,winStart,winEnd):

    countDict = {}
    for gThing in genomeThings:

        bStarts = gThing['blockStarts']
        bSizes = gThing['blockSizes']

        for b in range(0,len(bStarts)):
            for basePosition in range(bStarts[b],bStarts[b]+bSizes[b]+1):
                if basePosition not in countDict:
                    countDict[basePosition] = 0
                countDict[basePosition] += 1

    for basePosition,count in countDict.items():
        rectLeft = basePosition
        rectBottom = 0
        rectWidth = 1
        rectHeight = count
        rectangle=mplpatches.Rectangle((rectLeft,rectBottom)
                                       , rectWidth, rectHeight
                                       , facecolor='blue'
                                       , linewidth=0
                                       , zorder=10
                                      )
        panel.add_patch(rectangle)

    maxCount = max(list(countDict.values()))
    print(maxCount)

    panel.set_xlim(winStart,winEnd)
    panel.set_ylim(maxCount,0)

# For backward compatibility with old lecture code:
def assignStackingLevels(genomeThings,sortByEnds=False):
    return assignStackingLevels1(genomeThings,sortByEnds)

def assignStackingLevels2(genomeThings,sortByEnds=False):

    segments = []
    for i in range(0,len(genomeThings)):
        start = genomeThings[i]['start']
        end = genomeThings[i]['end']
        segments.append([start, end, i])
    if sortByEnds:
        segments = sorted(segments, key=lambda x: x[1])
    else:
        segments = sorted(segments, key=lambda x: x[0])
    
    level = 0
    numThings = len(segments)
    plotted = [0] * numThings
    for level in range(0,numThings):
        levelFrontEnd = 0
        for i in range(0,numThings):
            start,end,origIndex = segments[i]
            if not plotted[i] and start > levelFrontEnd:
                genomeThings[origIndex]['stackLevel'] = level
                plotted[i] = 1
                levelFrontEnd = end
        if sum(plotted) == numThings:
            break

    return level

def assignStackingLevels1(genomeThings,sortByEnds=False):

    segments = []
    for i in range(0,len(genomeThings)):
        start = genomeThings[i]['start']
        end = genomeThings[i]['end']
        segments.append([start, end, 0, i])
    if sortByEnds:
        segments = sorted(segments, key=lambda x: x[1])
    else:
        segments = sorted(segments, key=lambda x: x[0])

    ##################################################################################################
    # Stacking algorithm

    # Store first data point 
    first = segments.pop(0)
    plotted = [first]
    fronts = [first[1]]
    maxLevel = 0 # Store fronts maximum Y value

    for s,e,y,i in segments: #Iterate through remaining data points
        lagFrontLevel = np.argmin(fronts)
        lagFrontEnd = fronts[lagFrontLevel]

        if s < lagFrontEnd: # the new start coord is smaller than the front
            maxLevel += 1
            fronts.append(e)
            plotted.append([s,e,maxLevel,i])

        else: #Get position of lowest end point
            fronts[lagFrontLevel] = e
            plotted.append([s,e,lagFrontLevel,i])

    for s,e,y,i in plotted:
        genomeThings[i]['stackLevel'] = y

    return maxLevel

def parseGtfFile(filepath):
    transcriptChrom = {}
    transcriptBlockCount = {}
    transcriptBlockTypes = {}
    transcriptBlockStarts = {}
    transcriptBlockEnds = {}
    transcriptBlockSizes = {}
    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue 

            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue  
            attributes = {}
            for item in fields[8].split(";"):
                item = item.strip()
                if not item:
                    continue
                parts = item.split(" ", 1)
                key = parts[0]
                value = parts[1].strip().strip('"')
                attributes[key] = value

            transcript = attributes.get("transcript_id")

            chrom = fields[0]
            blockType = fields[2]
            blockStart = int(fields[3])
            blockEnd   = int(fields[4])

            if transcript not in transcriptBlockCount:
                transcriptChrom[transcript] = chrom
                transcriptBlockCount[transcript] = 0
                transcriptBlockTypes[transcript] = []
                transcriptBlockStarts[transcript] = []
                transcriptBlockEnds[transcript] = []
                transcriptBlockSizes[transcript] = []

            transcriptBlockCount[transcript] += 1
            transcriptBlockTypes[transcript].append(blockType)
            transcriptBlockStarts[transcript].append(blockStart-1)
            transcriptBlockEnds[transcript].append(blockEnd)
            transcriptBlockSizes[transcript].append(blockEnd-blockStart+1)

    genomeThings = []
    for transcript in transcriptBlockCount:
        gThing = {}
        gThing['chrom'] = transcriptChrom[transcript]
        gThing['blockCount'] = transcriptBlockCount[transcript]
        gThing['start'] = min(transcriptBlockStarts[transcript])
        gThing['end'] = max(transcriptBlockEnds[transcript])
        gThing['blockSizes'] = transcriptBlockSizes[transcript]
        gThing['blockStarts'] = transcriptBlockStarts[transcript]
        gThing['blockTypes'] = transcriptBlockTypes[transcript]
        gThing['stackLevel'] = None
        genomeThings.append(gThing)

    return genomeThings

def genomicOverlap(genomeThing,chrom,start,end):
    if genomeThing['chrom']==chrom and \
            genomeThing['start'] < end and \
            genomeThing['end'] > start:
        return True
    return False

def filterToWindow(genomeThings,winChrom,winStart,winEnd):
    windowThings = []
    for gThing in genomeThings:
        if genomicOverlap(gThing,winChrom,winStart,winEnd):
            windowThings.append(gThing)
    return windowThings

def getBlockInfo(btype):

    thin, med, thick = 0.1, 0.3, 0.5

    blockInfo = {
        'CDS' : [thick, 'tan', 2],
        'exon' : [med, 'pink', 2],
        'gene' : [thin, 'green', 1],
        'Selenocysteine' : [thick, 'purple', 4],
        'start_codon' : [thick, 'cyan', 3],
        'stop_codon' : [thick, 'red', 3],
        'transcript' : [thin, 'lightgreen', 1],
        'UTR' : [med, 'orange', 2]
    }

    defaultInfo = [thin,'black',1]

    if btype in blockInfo:
        return blockInfo[btype]

    return defaultInfo

def plotGenomeThings(genomeThings,panel,winChrom,winStart,winEnd, typeDict,sortByEnds=False) :

    numThings = len(genomeThings)

    # maxLevel = assignStackingLevels1(genomeThings,sortByEnds)
    maxLevel = assignStackingLevels2(genomeThings,sortByEnds)

    print('Reads now stacked, max level is',maxLevel)
    
    min_start = None
    max_end   = None

    numPlotted = 0
    for gThing in genomeThings:

        if not genomicOverlap(gThing,winChrom,winStart,winEnd):
            continue

        numPlotted += 1
        gStart = gThing['start']
        gEnd   = gThing['end']
        stackLevel = gThing['stackLevel']
        if stackLevel is None:
            stackLevel = numPlotted

        if min_start is None or gStart < min_start:
            min_start = gStart
        if max_end is None or gEnd > max_end:
            max_end = gEnd

        thickness = 0.1

        # Plot the connector line
        rectLeft = gStart
        rectBottom = stackLevel - 0.5 * thickness
        rectWidth = gEnd-gStart
        rectHeight = thickness
        rectangle=mplpatches.Rectangle((rectLeft,rectBottom)
                                       , rectWidth, rectHeight
                                       , facecolor='black'
                                       , linewidth=0
                                       , zorder=2
                                      )
        panel.add_patch(rectangle)

        blockCount = gThing['blockCount']
        blockSizes = gThing['blockSizes']
        blockStarts = gThing['blockStarts']
        blockTypes = gThing['blockTypes']

        for i in range(0,blockCount):

            if blockTypes[i] in typeDict:
                thickness,color,order = getBlockInfo(blockTypes[i])

                rectLeft = blockStarts[i]
                rectBottom = stackLevel - 0.5 * thickness
                rectWidth = blockSizes[i]
                rectHeight = thickness
                rectangle=mplpatches.Rectangle((rectLeft,rectBottom)
                                               , rectWidth, rectHeight
                                               , facecolor=color
                                               , linewidth=0
                                               , zorder=order
                                              )
                panel.add_patch(rectangle)


    panel.set_xlim(winStart, winEnd)
    panel.set_ylim(-1, maxLevel+1)

    return

def parsePslFile(filepath):
    # Initialize an empty list to store the alignment data
    genomeThings = [] 
    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue  # Skip header lines
            fields = line.strip().split("\t")
            if len(fields) < 21:
                continue  # Skip malformed lines that don't include all required fields

            genomeThings.append({
                "chrom": fields[13],
                # 16. tStart
                "start": int(fields[15]),
                # 17. tEnd
                "end": int(fields[16]),
                # 18. blockCount
                "blockCount": int(fields[17]),
                # 19. blockSizes
                "blockSizes": [int(x) for x in fields[18].rstrip(",").split(",")],
                # 21. tStarts
                "blockStarts": [int(x) for x in fields[20].rstrip(",").split(",")],
                # Type of block:
                "blockTypes": ["exon"] * int(fields[17]),
                # Height this thing gets displayed at.
                "stackLevel": None
            })
    return genomeThings

def my_swarmplot(y_data, panel, xPos, span, msize,panelWidth,panelHeight):
    panelXmin,panelXmax = panel.get_xlim()
    panelXrange = panelXmax - panelXmin
    panelYmin,panelYmax = panel.get_ylim()
    panelYrange = panelYmax - panelYmin
    collisionDistInches = msize / 72 / 2
    increment = collisionDistInches / 5 / panelWidth * panelXrange # data points

    # Create the allowed x-positions:
    allowedXpos = []
    for shift in np.arange(0,span/2,increment):
        allowedXpos.append(xPos + shift)
        allowedXpos.append(xPos - shift)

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
        panel.plot(x,y, marker='o', mew=0, linewidth=0, markersize=msize, color='black', alpha=0.01)

def make_panels(figureWidth, figureHeight, panelWidth, panelHeight):

    plt.figure(figsize=(figureWidth,figureHeight))

    relativePanelWidth=panelWidth/figureWidth
    relativePanelHeight=panelHeight/figureHeight

    panel1=plt.axes([0.5/figureWidth,0.5/figureHeight,relativePanelWidth,relativePanelHeight])
    panel2=plt.axes([2.5/figureWidth,0.5/figureHeight,relativePanelWidth,relativePanelHeight])
    panel3=plt.axes([4.0/figureWidth,1.1/figureHeight,0.1/figureWidth,0.3/figureHeight])

    return(panel1, panel2, panel3)

def finish_plot(panels, outFile, xmin, xmax, ymin, ymax):

    for panel in panels:
        panel.set_xlim(xmin, xmax)
        panel.set_ylim(ymin,ymax)

    plt.savefig(outFile, dpi=600)


def plot_images(panel):

    A = mplimg.imread('A.png')
    C = mplimg.imread('C.png')
    G = mplimg.imread('G.png')
    T = mplimg.imread('T.png')

    # imshow(img, left, right, bottom, top)

    panel.imshow(A, extent=[-10, -6, -12, -2])
    panel.imshow(C, extent=[-5, -3, -10, -6])
    panel.imshow(G, extent=[0, 8, 0, 10])
    panel.imshow(T, extent=[9,11,10,13])

    panel.imshow(G, extent=[8, 0, 0, 10])
    panel.imshow(A, extent=[-10, -6, -2, -12])

# positionFile, clusterFile, expressionFile, outFile, geneToPlot = runArgParser()
def runArgParser():
    # Create a parser
    parser = argparse.ArgumentParser()
    
    # Add an argument to detect from the command line.
    # The name after the “dash-dash” specifies the variable name to access
    parser.add_argument('--outFile','-o' ,type=str,action='store',help='output file')
    parser.add_argument('--posFile','-p' ,type=str,action='store',default='umap_coords.csv',help='positions file')
    parser.add_argument('--celltypeFile','-c' ,type=str,action='store',default='parse_meta.csv',help='positions file')
    parser.add_argument('--exprFile','-e' ,type=str,action='store',default='rna_counts.tsv', help='expression file')
    parser.add_argument('--geneToPlot','-g' ,type=str,action='store',default='CD8A',help='gene to plot')
    
    # Grab whatever the user typed in on the command line and store them
    args = parser.parse_args()
    
    # Access the values stored in the variables
    outFile=args.outFile
    posFile=args.posFile
    celltypeFile=args.celltypeFile
    exprFile=args.exprFile
    gene=args.geneToPlot
    
    if outFile is None:
        outFile = parser.prog.split('.')[0] + '.png'

    return (posFile,celltypeFile, exprFile, outFile,gene)

# cell2clustDict = parseClusters(clusterFile)
def parseClusters(clusterFile):
    cell2cluster = {}

    with open(clusterFile) as f:
        head = f.readline()
        for line in f:
            lineTuple = line.replace('"','').split(',')
            cell = 'X' + lineTuple[0].strip()
            cluster = lineTuple[7].strip()
            # print(cell, cluster)
            cell2cluster[cell] = cluster
    return(cell2cluster) 

# returns posList - cell,x,y
def parsePostions(positionsFile):
    posList = []
    with open(positionsFile) as f:
        header = f.readline()
        for line in f:
            cell, x, y = line.strip().replace('"','').split(',')
            cell = 'X' + cell
            # print(cell,x,y)
            posList.append((cell, float(x), float(y)))
    return posList

def plotLeft(panel, posList, cell2clustDict):

    clusters = set(cell2clustDict.values())
    num_colors = 15
    colors = plt.cm.tab20.colors[:num_colors]

    clusterDict = {}
    colorDict   = {}

    k = 0
    for cluster in clusters:
        clusterDict[cluster] = [[],[]]
        colorDict[cluster]   = colors[k % num_colors]
        print(cluster)
        k += 1

    for cell,x,y in posList:
        cluster = cell2clustDict[cell]
        color   = colorDict[cluster]
        clusterDict[cluster][0].append(x)
        clusterDict[cluster][1].append(y)
        panel.plot(x,y,marker='o',ms=1,color=color,mew=0)

    for cluster in clusterDict:
        xvals,yvals = clusterDict[cluster]
        # txt = panel.text(np.median(xvals),np.median(yvals),cluster, va='center',ha='center',fontsize=4)
        # txt.set_path_effects([PathEffects.withStroke(linewidth=1,foreground='white')])

def parseExpr(expressionFile, geneToPlot):

    exprDict = {}
    with open(expressionFile) as f:
        cells = f.readline().split('\t')
        for line in f:
            lineTuple = line.split('\t')
            gene,values = lineTuple[0], lineTuple[1:]
            if gene == geneToPlot:
                print("Found gene",geneToPlot)
                for i in range(0,len(cells),1):
                    exprDict[cells[i].strip()] = float(values[i])
                break
    return(exprDict)


def plotGeneExprOnRight(panel, posList, cell2exprDict, geneToPlot, xmin, xmax, ymin, ymax,
                        panelWidth, panelHeight, markerSize):

    rgb = colormaps['plasma'](np.linspace(0,1,101))
    gmin, gmax = np.percentile(list(cell2exprDict.values()),[0,100])
    for cell, x, y in posList:
        if cell in cell2exprDict:
            expr = cell2exprDict[cell]
            normExpr = int((expr - gmin) / (gmax - gmin) * 100)
            panel.plot(x,y,color=rgb[normExpr], marker='o', ms=markerSize,lw=0,mew=0,zorder=normExpr)
        else:
            print("Cell -->",cell,"<-- not found!")
    panel.text(xmin, ymin, geneToPlot, ha='left', va='bottom')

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

