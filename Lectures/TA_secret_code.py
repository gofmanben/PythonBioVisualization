import numpy as np

def swarmplot(panel,data,xcoord,pw,ph,xmin,xmax,ymin,ymax,space,size,facecolor):
    xr=xmax-xmin
    yr=ymax-ymin
    min_dist=size/72/2
    increment=((min_dist)/10/pw)*xr

    potential_x_positions=[]
    for x_shift in np.arange(0,space,increment):
        potential_x_positions.append(xcoord+x_shift)
        potential_x_positions.append(xcoord-x_shift)

    plotted_points=[]
    for y1 in data:
        used=False
        if len(plotted_points)==0:
            plotted_points.append((xcoord,y1))
            used=True
        else:
            compare_points=[]
            for x2,y2 in plotted_points:
                ydist=((((y1-y2)/yr)*ph)**2)**0.5
                if ydist<min_dist:
                     compare_points.append((x2,y2))
            if len(compare_points)>0:

                for x1 in potential_x_positions:
                   distances=[]
                   remove_list=[]
                   for x2,y2 in compare_points:
                        xdist=(((x1-x2)/xr)*pw)
                        ydist=(((y1-y2)/yr)*ph)
                        distance=((xdist**2)+(ydist**2))**0.5
                        distances.append(distance)
                        if distance>min_dist:
                            if x1>x2 and x2>xcoord:
                                remove_list.append((x2,y2))
                            if x1<x2 and x2<xcoord:
                                remove_list.append((x2,y2))
                        else:
                            break
                   if min(distances)>min_dist:
                        plotted_points.append((x1,y1))
                        used=True
                        break
                   else:
                        for point in remove_list:
                            compare_points.remove(point)
            else:
                plotted_points.append((xcoord,y1))
                used=True
        if used==False:
            break
    print(len(plotted_points))
    for x,y in plotted_points:
        color=facecolor
        panel.plot(x,y, markersize=size, marker='o', markeredgewidth=0,color=color,linewidth=0,zorder=5,alpha=1)

# divisions: the number of positions considered relative to the size of a point
#    E.g. divisions=10 means 10 points are considered next to each other spaced out 1/10th of the
#         the dist of a poiunt. Or divisions=0.5 means points must be spaced two point-widths
#         apart from each other.

def secret_swarmplot(fig,panel,data,space=1,point_size=0.75,divisions=10):
    xmin, xmax = panel.get_xlim()
    # ymin, ymax = np.percentile(data,[0,100])
    ymin, ymax = panel.get_ylim()
    pw = panel.get_window_extent().transformed(fig.dpi_scale_trans.inverted()).width
    ph = panel.get_window_extent().transformed(fig.dpi_scale_trans.inverted()).height

    xr=xmax-xmin
    yr=ymax-ymin

    # Minimum spacing between points (in units of inches)
    min_pack_dist=point_size/72

    # Create allowed x position shifts. Not too many
    # or might slow down code. Divide minimum size into
    # 10ths seems a good rule-of-thumb. But need to
    # convert this back into data point space (from inches)
    increment = point_size / divisions

    potential_x_positions=[]
    for x_shift in np.arange(0,space/2,increment):
        potential_x_positions.append(x_shift)
        potential_x_positions.append(-x_shift)

    plotted_points = []
    compare_points = {}
    for y1 in data:

        used=False
        if len(plotted_points)==0:
            plotted_points.append((0,y1))
            used=True
        else:

            # Find those points that are worth considering.
            # Any point that's y-dist is within our
            # minimum we will consider. Put another way, we
            # do *not* need to consider any points where the
            # y-dist is far enough because even placing
            # a point direcly above it will be fine.
            compare_points.clear()
            for x2,y2 in plotted_points:
                ydist = np.abs((y1-y2)/yr*ph)
                if ydist<min_pack_dist:
                     compare_points[(x2,y2)] = True

            compare_list = list(compare_points.keys())
            if len(compare_list)>0:
                for x1 in potential_x_positions:
                   closest = None

                   for (x2,y2) in compare_list:
                        xdist = (x1-x2)/xr*pw
                        ydist = (y1-y2)/yr*ph
                        dist  = (xdist**2 + ydist**2)**0.5

                        # store the dist to search for the
                        # minimum later (better could be to just
                        # record if this is the minimum seen?
                        if closest is None or dist<closest:
                            closest = dist

                        # If the dist is great enough for this
                        # position, we know it will be good enough
                        # for x-positions further out since we move
                        # outward on the x-axis. We can therefore
                        # mark it to remove from consideration from
                        # potential future consideration for further
                        # out x-positions if that should happen.
                        if dist>min_pack_dist:
                            if (x1>x2 and x1>0) or (x1<x2 and x1<0):
                                if (x2,y2) in compare_points:
                                    del compare_points[(x2,y2)]

                        # Quit checking because we already found a collision to
                        # some plotted point to this current x position so need
                        # to back out to get another allowed x position and start
                        # over.
                        else:
                            break

                   if closest >= min_pack_dist:
                        plotted_points.append((x1,y1))
                        used=True
                        break
            else:
                plotted_points.append((0,y1))
                used=True

        # Quits if a point didn't get plotted
        if used==False:
            break

    return plotted_points

def simple_beeswarm(y, nbins=None):
    """
    Returns x coordinates for the points in ``y``, so that plotting ``x`` and
    ``y`` results in a bee swarm plot.
    """
    y = np.asarray(y)
    if nbins is None:
        nbins = len(y) // 6

    # Get upper bounds of bins
    x = np.zeros(len(y))
    ylo = np.min(y)
    yhi = np.max(y)
    dy = (yhi - ylo) / nbins
    ybins = np.linspace(ylo + dy, yhi - dy, nbins - 1)

    # Divide indices into bins
    i = np.arange(len(y))
    ibs = [0] * nbins
    ybs = [0] * nbins
    nmax = 0
    for j, ybin in enumerate(ybins):
        f = y <= ybin
        ibs[j], ybs[j] = i[f], y[f]
        nmax = max(nmax, len(ibs[j]))
        f = ~f
        i, y = i[f], y[f]
    ibs[-1], ybs[-1] = i, y
    nmax = max(nmax, len(ibs[-1]))

    # Assign x indices
    dx = 1 / (nmax // 2)
    for i, y in zip(ibs, ybs):
        if len(i) > 1:
            j = len(i) % 2
            i = i[np.argsort(y)]
            a = i[j::2]
            b = i[j+1::2]
            x[a] = (0.5 + j / 3 + np.arange(len(b))) * dx
            x[b] = (0.5 + j / 3 + np.arange(len(b))) * -dx

    return x

