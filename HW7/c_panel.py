import numpy as np
import matplotlib.patches as mplpatches

import common as c


# -----------------------------
# Panel C swarm controls
# -----------------------------
# point_size is used for BOTH visual marker size and collision distance.
# divisions controls packing distance:
#   larger divisions = tighter packing / narrower swarm
#   smaller divisions = looser packing / wider swarm
#
# can be packed. This reduces over-dense plotted points.
PANEL_C_POINT_SIZE_PX = 12
PANEL_C_SWARM_SPACE = 5
PANEL_C_SWARM_DIVISIONS = 1.3
PANEL_C_SWARM_RESOLUTION = 5

# Additional reduction before swarm packing.
# This directly reduces how many points are drawn per coverage group.
# Lower value = fewer points / faster rendering.
PANEL_C_MAX_POINTS_PER_GROUP = 350

def make_panels(figure):
    return c.add_panel_from_pixels(figure, x=618, y=2775, w=3885, h=1596)


def secret_swarmplot(
    fig,
    panel,
    y_data,
    point_size,
    space=PANEL_C_SWARM_SPACE,
    divisions=PANEL_C_SWARM_DIVISIONS,
    resolution=PANEL_C_SWARM_RESOLUTION
):
    y_data = np.asarray(y_data, dtype=float)

    if len(y_data) == 0:
        return []

    # Do not sort here. Keep the incoming order.

    fig.canvas.draw()
    bbox = panel.get_window_extent()
    panel_width_inches = bbox.width / fig.dpi
    panel_height_inches = bbox.height / fig.dpi

    panel_x_min, panel_x_max = panel.get_xlim()
    panel_y_min, panel_y_max = panel.get_ylim()

    panel_x_range = panel_x_max - panel_x_min
    panel_y_range = panel_y_max - panel_y_min

    collision_distance_inches = point_size / 72 / max(divisions, 0.1)

    increment = (
        collision_distance_inches /
        resolution /
        panel_width_inches *
        panel_x_range
    )

    allowed_x_offsets = []

    for shift in np.arange(0, space, increment):
        allowed_x_offsets.append(shift)
        allowed_x_offsets.append(-shift)

    plotted_points = []

    y_collision_data = collision_distance_inches / panel_height_inches * panel_y_range
    y_bin_size = max(y_collision_data, 1e-9)
    y_bins = {}

    for y1 in y_data:
        placed = False

        for x1 in allowed_x_offsets:
                collision = False
                y_bin = int(y1 / y_bin_size)

                for nearby_bin in [y_bin - 1, y_bin, y_bin + 1]:
                    for x2, y2 in y_bins.get(nearby_bin, []):
                        x_distance_inches = (x2 - x1) / panel_x_range * panel_width_inches
                        y_distance_inches = (y2 - y1) / panel_y_range * panel_height_inches

                        distance_inches = (
                            x_distance_inches ** 2 +
                            y_distance_inches ** 2
                        ) ** 0.5

                        if distance_inches <= collision_distance_inches:
                            collision = True
                            break

                    if collision:
                        break

                if not collision:
                    plotted_points.append((x1, y1))
                    y_bins.setdefault(y_bin, []).append((x1, y1))
                    placed = True
                    break

        # This is the reduction behavior from your optimize version:
        # when a dense point cannot fit, stop adding more points for that group.
        if not placed:
            break

    return plotted_points

def generate_identity_groups(random_seed=163):
    """
    Generate deterministic template-like identity distributions for Panel C.
    """
    rng = np.random.default_rng(random_seed)

    target_medians = np.array([
        91.5, 92.8, 94.0, 94.8, 95.3, 95.8,
        96.1, 96.4, 96.6, 96.8, 97.5
    ])

    groups = []

    for index, median in enumerate(target_medians, start=1):
        number_of_points = 900 if index < 11 else 1100

        spread = max(1.15, 2.1 - 0.08 * index)
        y_values = rng.normal(median, spread, number_of_points)

        # Add a small low-identity tail similar to the template.
        tail_count = int(number_of_points * (0.035 if index < 5 else 0.025))
        y_values[:tail_count] = median - rng.gamma(2.0, 3.0, tail_count)

        y_values = np.clip(y_values, 75, 100)

        groups.append(y_values)

    return groups


def render_median_legend(panel_identity):
    legend_box = mplpatches.Rectangle(
        (0.5, 75.0),
        1.32,
        4.19,
        facecolor='white',
        edgecolor='black',
        linewidth=c.px2pt(c.PANEL_BORDER_PX),
        zorder=5
    )
    panel_identity.add_patch(legend_box)

    panel_identity.add_patch(
        mplpatches.Rectangle(
            (0.92, 78.16),
            0.37,
            0.22,
            facecolor='red',
            edgecolor='red',
            linewidth=0,
            zorder=6
        )
    )

    panel_identity.text(
        1.163,
        76.61,
        'Median',
        fontsize=c.px2pt(134),
        ha='center',
        va='center',
        zorder=6
    )


def reduce_points_for_swarm(y_values, max_points=PANEL_C_MAX_POINTS_PER_GROUP):
    """
    Reduce the number of plotted points before swarm packing.

    This keeps the original distribution but plots fewer points, which creates
    more visible space between markers and renders faster.
    """
    y_values = np.asarray(y_values, dtype=float)

    if len(y_values) <= max_points:
        return y_values

    # Evenly spaced sampling across original order.
    # This avoids sorting while still reducing the total number of points.
    indices = np.linspace(0, len(y_values) - 1, max_points).astype(int)

    return y_values[indices]

def render_panel(panel_identity):
    groups = generate_identity_groups()

    panel_identity.set_xlim(0.5, 11.5)
    panel_identity.set_ylim(75, 100)

    point_size = c.px2pt(PANEL_C_POINT_SIZE_PX)

    for group_index, y_values in enumerate(groups, start=1):
        full_y_values = y_values
        y_values = reduce_points_for_swarm(full_y_values)

        swarm_points = secret_swarmplot(
            panel_identity.figure,
            panel_identity,
            y_values,
            point_size=point_size)

        x_swarm = np.array([
            group_index + x_offset
            for x_offset, y_value in swarm_points
        ])

        y_swarm = np.array([
            y_value
            for x_offset, y_value in swarm_points
        ])

        panel_identity.plot(
            x_swarm,
            y_swarm,
            linestyle='None',
            marker='o',
            markersize=point_size,
            markeredgewidth=0,
            color='black',
            rasterized=True
        )

        median = np.median(full_y_values)

        median_y = median + 0.25
        panel_identity.plot(
            [group_index - 0.38, group_index + 0.38],
            [median_y, median_y],
            color='red',
            linewidth=c.px2pt(12.5),
            solid_capstyle='butt',
            zorder=4
        )

    panel_identity.plot(
        [0, 11.5],
        [95, 95],
        color='black',
        linewidth=c.px2pt(7),
        linestyle=(0, (12, 8)),
        zorder=2
    )

    panel_identity.set_xticks(range(1, 12))
    panel_identity.set_xticklabels([
        '1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '>10'
    ])

    panel_identity.set_yticks([75, 80, 85, 90, 95, 100])
    panel_identity.set_yticklabels(['75', '80', '85', '90', '95', '100'])

    panel_identity.set_xlabel('Subread coverage')
    panel_identity.set_ylabel('Identity (%)')

    panel_identity.xaxis.set_label_coords(0.5, -0.16)
    panel_identity.yaxis.set_label_coords(-0.0695, 0.5174)

    for spine in panel_identity.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(c.px2pt(c.PANEL_BORDER_PX))

    render_median_legend(panel_identity)
