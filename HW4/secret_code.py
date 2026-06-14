import numpy as np

"""
Compute x-offsets for a swarm plot to avoid point overlap.

Parameters
----------
fig : matplotlib.figure.Figure
    The figure object used for rendering (needed for coordinate conversion).

panel : matplotlib.axes.Axes
    The axis where the swarm plot is drawn (used to get dimensions and limits).

y_data : array-like
    The y-values (e.g., percent identity) to be plotted.

space : float
    Maximum horizontal spread (in data coordinates) from the center position.

point_size : float
    Marker size (used to calculate minimum collision distance in inches).

divisions : float, optional (default=1)
    Scaling factor for collision distance; higher values allow tighter packing.

resolution : int, optional (default=5)
    Controls how finely x-offset positions are sampled. Higher values = smoother but slower.

seaborn : bool, optional (default=True)
    If True, distribute points symmetrically left/right from center (like seaborn swarmplot).

optimize : bool, optional (default=False)
    If True, use a faster collision detection method based on y-binning.
    If False, use the original full pairwise distance check (slower but simpler).

Returns: list of tuple
    A list of (x_offset, y_value) for points that were successfully placed  without overlapping.
"""
def secret_swarmplot(fig, panel, y_data, space, point_size, divisions=1, resolution=5, seaborn=True, optimize=False):

    y_data = np.asarray(y_data, dtype=float)
    if len(y_data) == 0:
        return []

    fig.canvas.draw()
    bbox = panel.get_window_extent()
    panelWidth = bbox.width / fig.dpi
    panelHeight = bbox.height / fig.dpi

    # lecture8.py
    xPos = 0 # changed xPos = 11
    panelXmin,panelXmax = panel.get_xlim()
    panelXrange = panelXmax - panelXmin
    panelYmin,panelYmax = panel.get_ylim()
    panelYrange = panelYmax - panelYmin
    collisionDistInches = point_size / 72 / max(divisions, 0.1)
    increment = collisionDistInches / resolution / panelWidth * panelXrange # data points

    # Create the allowed x-positions:
    allowedXpos = []
    for shift in np.arange(0, space, increment):
        allowedXpos.append(xPos + shift)
        if seaborn: # add mirrored positions for a more "beeswarm" look
            allowedXpos.append(xPos - shift)

    # Loop over our data points and plot if they dont overlap with what's already plotted
    plottedPoints = []

    if optimize: # pre-calculate y bins for faster collision checking 
        yCollisionData = collisionDistInches / panelHeight * panelYrange
        yBinSize = yCollisionData
        yBins = {}

    # Loop over our data points and plot if they dont overlap with what's already plotted
    for y1 in y_data:
    
        for x1 in allowedXpos:

            if not optimize:
                # lecture8.py
                minDistInches = None

                for x2,y2 in plottedPoints:
                    xDistInches = (x2-x1) / panelXrange * panelWidth
                    yDistInches = (y2-y1) / panelYrange * panelHeight
                    distInches  = (xDistInches**2 + yDistInches**2)**0.5

                    if minDistInches is None or distInches < minDistInches:
                        minDistInches = distInches

                if minDistInches is None or minDistInches > collisionDistInches:
                    plottedPoints.append((x1, y1))
                    break # stop checking other x-positions if we've placed the point
            else:
                placed = False # track if point was placed, to stop checking other x-positions if not
                collision = False # track if there's a collision, to stop checking other nearby points
                yBin = int(y1 / yBinSize) # calculate which y-bin this point falls into

                # Check nearby bins for potential collisions.
                for nearbyBin in [yBin - 1, yBin, yBin + 1]:
                    for x2, y2 in yBins.get(nearbyBin, []):
                        xDistInches = (x2 - x1) / panelXrange * panelWidth
                        yDistInches = (y2 - y1) / panelYrange * panelHeight
                        distInches = (xDistInches**2 + yDistInches**2)**0.5

                        if distInches <= collisionDistInches: # if any point is too close, we have a collision and can stop checking further
                            collision = True
                            break

                    if collision: # improve speed by breaking out of loop early if collision found
                        break

                # Only place the point if no collision was found.
                if not collision:
                    plottedPoints.append((x1, y1))
                    yBins.setdefault(yBin, []).append((x1, y1))
                    placed = True
                    break # stop checking other x-positions if we've placed the point

        if optimize and not placed: # if we couldn't place the point at any x-position, we can stop trying to place it at all
            # print(f"Could not place point at y={y1} after checking all x-positions.")
            break # stop trying to place remaining points if one couldn't be placed

    return plottedPoints