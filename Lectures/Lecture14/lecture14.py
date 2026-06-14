# import our libraries
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches
import numpy as np
from scipy import stats

# Import the library
import argparse

# Commenting out the code I don't provide.
from my_functions import *

def iqrCalc(data):
    q1,q3 = np.percentile(data,[25,75])
    iqr   = q3-q1
    return(iqr)

def permutation_test(group1,group2,numIter,metricFunc):
    pval = None

    metric1 = metricFunc(group1)
    metric2 = metricFunc(group2)
    diff    = abs(metric1 - metric2)

    combined = np.concatenate([group1, group2], axis=None)

    len1 = len(group1)
    extreme = 0
    for i in range(0,numIter):
        np.random.shuffle(combined)
        new1 = combined[:len1]
        new2 = combined[len1:]
        metric1 = metricFunc(new1)
        metric2 = metricFunc(new2)
        newDiff = abs(metric1 - metric2)
        # print(diff, newDiff)

        if newDiff > diff:
            extreme += 1

    return(extreme/numIter)

# Create a parser
parser = argparse.ArgumentParser()

# Add an argument to detect from the command line.
# The name after the “dash-dash” specifies the variable name to access
parser.add_argument('--outFile','-o' ,type=str,action='store',help='output file')
parser.add_argument('--posFile','-p' ,type=str,action='store',default='BME163_Input_Data_Week3.position.tsv',help='positions file')
parser.add_argument('--celltypeFile','-c' ,type=str,action='store',default='BME163_Input_Data_Week3.celltype.tsv',help='positions file')
parser.add_argument('--markerSize','-m' ,type=str,action='store',default='3',help='marker size')

# Grab whatever the user typed in on the command line and store them
args = parser.parse_args()

# Access the values stored in the variables
outFile=args.outFile
posFile=args.posFile
celltypeFile=args.celltypeFile

if outFile is None:
    outFile = parser.prog.split('.')[0] + '.png'


# print(mpl.get_configdir())

# Variable to track figure width and height in inches:
figureWidth  = 7
figureHeight = 8

# Create the figure
fig = plt.figure(figsize=(figureWidth,figureHeight))


plt.style.use('BME163')

# Variables for dimensions and placement of panels (also in inches)
panel1Left   = 1
panel1Bottom = 1
panelWidth  = 5
panelHeight = 2
panel2Left   = 1
panel2Bottom = 5

# Marker size
msize = int(args.markerSize)

# Create the panels using the axes() function. The function expects
# values in the range of "fractions" of the figure (between 0 and 1)
# so convert from inches to these relative values.
panel1=plt.axes([panel1Left/figureWidth,panel1Bottom/figureHeight,
                 panelWidth/figureWidth,panelHeight/figureHeight])

panel2=plt.axes([panel2Left/figureWidth,panel2Bottom/figureHeight,
                 panelWidth/figureWidth,panelHeight/figureHeight])



# Lets generate some data
# x_data = np.array(np.random.normal(mean, stdev, num_points))
numSamples = 400
y1_data = np.random.normal(50, 30, numSamples)
y2_data = np.random.normal(75, 30, int(0.5*numSamples))
y3_data = np.random.normal(25, 30, int(0.5*numSamples))
y4_data = np.concatenate([y2_data,y3_data],axis=None)
# y4_data = np.random.normal(60,10,numSamples)

panel = panel2

# Boxplots
panel.boxplot([y1_data], positions=[1], widths=[0.5], zorder=10)
panel.boxplot([y4_data], positions=[3], widths=[0.5], zorder=10)

# Violin plot
panel.violinplot([y1_data], positions=[5], widths=[0.5])
panel.violinplot([y4_data], positions=[7], widths=[0.5])

# Swarm plot
span = 2
my_swarmplot(y1_data, panel, 9, span, msize,panelWidth,panelHeight)
my_swarmplot(y4_data, panel, 11, span, msize,panelWidth,panelHeight)

# Adjust panel's dimensions
panel.set_xlim(0,13)
panel.set_ylim(-30,150)

stat,pval = stats.ttest_ind(y1_data,y4_data)
lpval = None
if pval == 0:
    lpval = 20
else:
    lpval = -np.log10(pval)
print("T-test result:",stat,pval,lpval)

stat,pval = stats.mannwhitneyu(y1_data,y4_data)
lpval = None
if pval == 0:
    lpval = 20
else:
    lpval = -np.log10(pval)
print("MWU-test result:",stat,pval,lpval)

numIterations = 100000
pval = permutation_test(y1_data,y4_data,numIterations,iqrCalc)
lpval = None
if pval == 0:
    lpval = 20
else:
    lpval = -np.log10(pval)
print("Permutation-test result:",pval,lpval)

# save the figure
plt.savefig(outFile, dpi=600)


