import time
t0 = time.time()


import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as pat
import numpy as np
import argparse
import matplotlib.patheffects as patheffects
# Load style sheet
plt.style.use('BME163')
plt.rcParams['svg.fonttype'] = 'none'

############################################################################################
# Generate random coordinates
low, high, n = [0, 100, 50]
start_coords = np.random.uniform(low, high, size = n)
end_coords = [np.random.uniform(x, high, size = 1) for x in start_coords]

# Group coords into intervals
exp = np.column_stack((start_coords, end_coords))
# Sort by start coord
indices = np.argsort(exp[:, 0])
exp = [exp[x] for x in indices]

##################################################################################################
# Plotting algorithm

# Store first data point 
plotted = [[exp[0][0], exp[0][1], 0]] # Store array of [start, end, y] <---- Store all coordinates 
current = np.array([[exp[0][0], exp[0][1], 0]]) # <---- Important. This is the plotting front
max_y = 0 # Store current maximum Y value

for new in exp[1:]: #Iterate through remaining data points
    l, h = new
    min_end = min(list(current[:, 1]))
    
    if min_end > l: # the new start coord is larger than the min end coord, store at new y coord
        max_y += 1
        current = np.append(current, [[l, h, max_y]], axis=0)
        plotted = np.append(plotted, [[l, h, max_y]], axis=0)
        
    else: #Get position of lowest end point
        
        # Get position of current min end value
        current_idx = current[:, 1] == min_end # binary list with min value marked
        current_pos = np.arange(0, len(current), 1)[current_idx][0] # actual position of min end
        
        y = current[current_pos, 2] # Get y coordinate of lowest end point

        current[current_pos, :] = [l, h, y] # Replace array in position
        plotted = np.append(plotted, [[l, h, y]], axis=0)

# Plot data
fig, (ax1, ax2) = plt.subplots(2, 1, figsize = (5, 5))

# Plot unsorted bars
ax1.set_title('unstacked')
ax1.set_xlim(low, high)
ax1.set_ylim(-1, n)
for y, [s,e] in enumerate(exp):
    ax1.plot([s,e], [y, y])


# Plot sorted bars
ax2.set_title('stacked')
ax2.set_xlim(low, high)
ax2.set_ylim(-1, n)
for [s,e, y] in plotted:
    ax2.plot([s,e], [y, y])

plt.savefig('stacking_test.png', dpi = 600)

t1 = time.time()

print((t1-t0)/60, 'Minutes')
