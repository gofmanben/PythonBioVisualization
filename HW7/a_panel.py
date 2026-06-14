import numpy as np
import matplotlib.patches as mplpatches

import common as c


def make_panels(figure):
    panel_top = c.add_panel_from_pixels(figure, x=1003, y=455, w=1202, h=302)
    panel_left = c.add_panel_from_pixels(figure, x=620, y=840, w=300, h=1200)
    panel_main = c.add_panel_from_pixels(figure, x=1003, y=840, w=1202, h=1200)

    for panel in [panel_main, panel_left, panel_top]:
        for spine in panel.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(c.px2pt(c.PANEL_BORDER_PX))

    return (panel_top, panel_left, panel_main)


def render_top_panel(panel_top, x_edges, x_hist):
    panel_top.set_xlim(c.PANEL_A_AXIS_MIN, c.PANEL_A_AXIS_MAX)
    panel_top.set_ylim(0, 20)
    panel_top.set_xticks([])
    panel_top.set_yticks([0, 20])
    panel_top.set_ylabel('# of\ngenes', rotation=90, 
        linespacing=1.4, labelpad=c.px2pt(20.83), y=0.515)

    for index, height in enumerate(x_hist):
        panel_top.add_patch(
            mplpatches.Rectangle(
                (x_edges[index], 0),
                x_edges[index + 1] - x_edges[index],
                height,
                facecolor='grey',
                edgecolor='black',
                linewidth=c.px2pt(c.HISTOGRAM_BORDER_PX)
            )
        )


def render_left_panel(panel_left, y_edges, y_hist, expression_ticks):
    panel_left.set_xlim(20, 0)
    panel_left.set_ylim(c.PANEL_A_AXIS_MIN, c.PANEL_A_AXIS_MAX)
    panel_left.set_xticks([20, 0])
    panel_left.set_xlabel('# of\ngenes', 
        linespacing=1.45, labelpad=c.px2pt(12.5), x=0.44)
    panel_left.set_yticks(expression_ticks)
    panel_left.set_yticklabels(['0', '5', '10', '15'])
    panel_left.set_ylabel('Replicate 2 (RPM)', labelpad=c.px2pt(43.34))

    for index, width in enumerate(y_hist):
        panel_left.add_patch(
            mplpatches.Rectangle(
                (0, y_edges[index]),
                width,
                y_edges[index + 1] - y_edges[index],
                facecolor='grey',
                edgecolor='black',
                linewidth=c.px2pt(c.HISTOGRAM_BORDER_PX)
            )
        )


def render_main_panel(panel_main, x_plot_values, y_plot_values, expression_ticks):
    panel_main.plot(
        x_plot_values,
        y_plot_values,
        linestyle='None',
        marker='o',
        markersize=c.px2pt(c.MARKER_SIZE_PX),
        markeredgewidth=0,
        color='black',
        alpha=0.1,
        rasterized=True
    )

    panel_main.set_xlim(c.PANEL_A_AXIS_MIN, c.PANEL_A_AXIS_MAX)
    panel_main.set_ylim(c.PANEL_A_AXIS_MIN, c.PANEL_A_AXIS_MAX)
    panel_main.set_xticks(expression_ticks)
    panel_main.set_xticklabels(['0', '5', '10', '15'])
    panel_main.set_yticks([])
    panel_main.set_xlabel('Replicate 1 (RPM)',
        labelpad=c.px2pt(77), x=0.496)


def enforce_template_shape(raw_counts):
    counts = np.asarray(raw_counts, dtype=float).copy()

    if len(counts) != c.PANEL_A_HIST_BARS:
        old_positions = np.linspace(0, 1, len(counts))
        new_positions = np.linspace(0, 1, c.PANEL_A_HIST_BARS)
        counts = np.interp(new_positions, old_positions, counts)

    counts = np.sort(counts)[::-1]

    if len(counts) > 1:
        counts[1] = 0

    return counts


def article_formula_filter_points(x_values, y_values):
    """
    https://www.researchgate.net/figure/Scatter-plot-of-the-log10-rpm-in-two-samples-A-Scatter-plot-of-the-log10-rpm-in-two_fig1_47808613

    Article-inspired filtering using:
        log(T1) = log(T0) + delta / 2
        log(T2) = log(T0) - delta / 2
    """
    sigma = 0.122
    low_count_extra_sigma = 0.55
    low_count_decay = 1.50
    z_limit = 2.25
    random_seed = 163

    log_t1 = np.asarray(x_values) # log(T1)
    log_t2 = np.asarray(y_values) # log(T2)

    log_t0 = (log_t1 + log_t2) / 2
    log_delta = log_t1 - log_t2

    sigma_local = sigma + low_count_extra_sigma * np.exp(
        -(log_t0 - c.PANEL_A_AXIS_MIN) / low_count_decay
    )
    z_score = np.abs(log_delta) / sigma_local

    inside_panel = (
        np.isfinite(log_t1) &
        np.isfinite(log_t2) &
        (log_t1 >= c.PANEL_A_AXIS_MIN) &
        (log_t1 <= c.PANEL_A_AXIS_MAX) &
        (log_t2 >= c.PANEL_A_AXIS_MIN) &
        (log_t2 <= c.PANEL_A_AXIS_MAX)
    )

    keep_probability = np.exp(-0.5 * (z_score / z_limit) ** 2)
    rng = np.random.default_rng(random_seed)
    keep_mask = inside_panel & (rng.random(len(log_t1)) <= keep_probability)

    return log_t1[keep_mask], log_t2[keep_mask]


# Optional
def increase_low_count_stripe_spacing(x_values, y_values):
    """Fine-control the first low-count/start marker stripes."""
    x_values = np.asarray(x_values).copy()
    y_values = np.asarray(y_values).copy()

    axis_size = c.PANEL_A_AXIS_MAX - c.PANEL_A_AXIS_MIN
    x_shift_data = c.LOW_COUNT_START_X_SHIFT_PX * axis_size / c.PANEL_A_MAIN_WIDTH_PX
    y_shift_data = c.LOW_COUNT_START_Y_SHIFT_PX * axis_size / c.PANEL_A_MAIN_HEIGHT_PX

    def shift_one_axis(values, data_shift):
        distance_from_floor = values - c.PANEL_A_AXIS_MIN
        non_floor = distance_from_floor > 1e-9
        weight = np.clip(1 - distance_from_floor, 0, 1)

        shifted = values.copy()
        shifted[non_floor] = shifted[non_floor] + data_shift * weight[non_floor]
        return shifted

    x_shifted = shift_one_axis(x_values, x_shift_data)
    y_shifted = shift_one_axis(y_values, y_shift_data)

    inside_panel = (
        np.isfinite(x_shifted) &
        np.isfinite(y_shifted) &
        (x_shifted >= c.PANEL_A_AXIS_MIN) &
        (x_shifted <= c.PANEL_A_AXIS_MAX) &
        (y_shifted >= c.PANEL_A_AXIS_MIN) &
        (y_shifted <= c.PANEL_A_AXIS_MAX)
    )

    return x_shifted[inside_panel], y_shifted[inside_panel]