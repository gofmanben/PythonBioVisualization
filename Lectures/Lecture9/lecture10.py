# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np
import matplotlib.patheffects as PathEffects
# import colormaps as cm
from matplotlib import colormaps
import matplotlib.image as mplimg


# Import the library
import argparse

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
    parser.add_argument('--exprFile','-e' ,type=str,action='store',default='rna_counts.sampled.tsv', help='expression file')
    parser.add_argument('--geneToPlot','-g' ,type=str,action='store',help='gene to plot')
    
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

#    posList        = parsePostions(positionsFile)
def parsePostions(positionsFile):
    posList = []
    with open(positionsFile) as f:
        header = f.readline()
        for line in f:
            cell, x, y = line.strip().replace('"','').split(',')
            cell = 'X' + cell
            print(cell,x,y)
            posList.append((cell, float(x), float(y)))
    return posList

def plotLeft(panel, posList, cell2clustDict):

    clusters = set(cell2clustDict.values())
    num_colors = len(clusters)
    colors = plt.cm.tab20.colors[:11]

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
        txt = panel.text(np.median(xvals),np.median(yvals),cluster, va='center',ha='center',fontsize=4)
        txt.set_path_effects([PathEffects.withStroke(linewidth=1,foreground='white')])

def main():
    figureWidth  = 5
    figureHeight = 3
    panelWidth   = 1.5
    panelHeight  = 1.5
    markerSize   = 2
    xmin, xmax, ymin, ymax = -18,18,-18,18

    outFile = 'lecture10.png'
    panel1, panel2, panel3 = make_panels(figureWidth, figureHeight, panelWidth, panelHeight)

    # Plot letters
    plot_images(panel2)

    positionFile, clusterFile, expressionFile, outFile, geneToPlot = runArgParser()

    # print(positionFile, clusterFile,expressionFile,outFile,geneToPlot) 

    cell2clustDict = parseClusters(clusterFile)

    posList        = parsePostions(positionFile)

    plotLeft(panel1, posList, cell2clustDict)

    # ploptDensityOnRight(panel2, posList,
    #                     xmin, xmax, ymin, ymax, panelWidth, panelHeight,
    #                     markerSize)
    
    finish_plot([panel1, panel2], outFile, xmin, xmax, ymin, ymax)

main()

