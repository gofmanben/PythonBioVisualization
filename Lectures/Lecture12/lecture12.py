# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np
import matplotlib.patheffects as PathEffects
import matplotlib.image as mplimg
from my_functions import *

def main():
    figureWidth  = 5
    figureHeight = 3
    panelWidth   = 1.5
    panelHeight  = 1.5
    markerSize   = 1
    xmin, xmax, ymin, ymax = -18,18,-18,18

    outFile = 'lecture10.png'
    panel1, panel2, panel3 = make_panels(figureWidth, figureHeight, panelWidth, panelHeight)

    # Plot letters
    # plot_images(panel2)

    positionFile, clusterFile, expressionFile, outFile, geneToPlot = runArgParser()

    # print(positionFile, clusterFile,expressionFile,outFile,geneToPlot) 

    cell2clustDict = parseClusters(clusterFile)

    posList        = parsePostions(positionFile)

    plotLeft(panel1, posList, cell2clustDict)

    # ploptDensityOnRight(panel2, posList,
    #                     xmin, xmax, ymin, ymax, panelWidth, panelHeight,
    #                     markerSize)

    cell2exprDict = parseExpr(expressionFile, geneToPlot)

    plotGeneExprOnRight(panel2, posList, cell2exprDict, geneToPlot, xmin, xmax, ymin, ymax,
                        panelWidth, panelHeight, markerSize)

    finish_plot([panel1, panel2], outFile, xmin, xmax, ymin, ymax)

main()

