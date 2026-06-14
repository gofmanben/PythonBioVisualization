import numpy as np

import common as c

def make_panels(figure):
    return c.add_panel_from_pixels(figure, x=2920, y=454, w=1584, h=1587)

def render_panel(panel_log, label_genes, random_seed=163):
    black_x, black_y, red_x, red_y = generate_template_volcano_points(
        random_seed=random_seed
    )

    panel_log.plot(
        black_x,
        black_y,
        linestyle='None',
        marker='o',
        markersize=c.px2pt(c.MARKER_SIZE_PX),
        markeredgewidth=0,
        color='black',
        alpha=1,
        rasterized=True
    )

    panel_log.plot(
        red_x,
        red_y,
        linestyle='None',
        marker='o',
        markersize=c.px2pt(c.MARKER_SIZE_PX),
        markeredgewidth=0,
        color='red',
        alpha=1,
        rasterized=True
    )

    panel_log.set_xlim(-12, 12)
    panel_log.set_ylim(0, 60)
    panel_log.set_xticks([-10, 0, 10])
    panel_log.set_yticks([0, 20, 40, 60])

    panel_log.set_xlabel(r'log$_2$(fold change)',
        labelpad=c.px2pt(72), x=0.5)
    panel_log.set_ylabel(r'-log$_{10}$(p-value)',
        labelpad=c.px2pt(72), y=0.5)

    for spine in panel_log.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(c.px2pt(c.PANEL_BORDER_PX))

    """
    Place labels at template-matching coordinates.
    """
    template_label_positions = {
        'Gdf11': (-8.1, 41.1),
        'Ccdc24': (-7.8, 31.8),
        'mt-Nd1': (-4.80, 46.3),
        'mt-Nd4': (-4.23, 44.3),
    }

    template_label_points = {
        'Gdf11': (-7.7, 41.1),
        'Ccdc24': (-7.55, 31.8),
        'mt-Nd1': (-4.5, 46.2),
        'mt-Nd4': (-3.9, 44.2),
    }

    for gene in label_genes:
        if gene not in template_label_positions:
            continue

        point_x, point_y = template_label_points[gene]
        text_x, text_y = template_label_positions[gene]

        panel_log.plot(
            point_x,
            point_y,
            linestyle='None',
            marker='o',
            markersize=c.px2pt(c.MARKER_SIZE_PX),
            markeredgewidth=0,
            color='red',
            alpha=1,
            rasterized=True,
            zorder=8
        )

        panel_log.text(
            text_x,
            text_y,
            gene,
            fontsize=c.px2pt(65),
            ha='right',
            va='center',
            clip_on=False,
            zorder=10
        )

def parse_gene_list(gene_string):
    return [
        gene.strip()
        for gene in gene_string.split(',')
        if gene.strip()
    ]

def generate_template_volcano_points(random_seed=163):
    rng = np.random.default_rng(random_seed)

    # Dense center cloud near x=0, mostly low y-values.
    n_center = 1700
    center_x = rng.normal(0, 1.75, n_center)
    center_x = np.clip(center_x, -8.5, 8.5)

    center_y = rng.gamma(0.85, 1.45, n_center)
    center_y += 0.06 * np.abs(center_x) ** 2.25
    center_y += rng.normal(0, 0.20, n_center)
    center_y = np.clip(center_y, 0, 26)

    # Curved low black arms.
    # Reduced horizontal range to avoid excessive side spray.
    n_arm = 650
    left_arm_x = -rng.uniform(1.2, 8.2, n_arm)
    right_arm_x = rng.uniform(1.2, 8.2, n_arm)

    left_arm_y = 0.045 * np.abs(left_arm_x) ** 2.35 + rng.normal(0, 0.22, n_arm)
    right_arm_y = 0.045 * np.abs(right_arm_x) ** 2.35 + rng.normal(0, 0.22, n_arm)

    # Medium-height black points above the main cloud.
    n_mid = 130
    mid_x = rng.normal(0, 2.7, n_mid)
    mid_y = rng.gamma(1.4, 3.2, n_mid) + 3.0
    mid_y = np.clip(mid_y, 4, 28)

    black_x = np.concatenate([center_x, left_arm_x, right_arm_x, mid_x])
    black_y = np.concatenate([center_y, left_arm_y, right_arm_y, mid_y])
    black_y = np.clip(black_y, 0, 60)

    # Red significant points on both sides.
    n_red_left = 48
    n_red_right = 62

    # Generate extra red candidates, then filter low points.
    # This avoids np.clip(..., 10, ...) creating a flat horizontal red line.
    red_left_x_candidates = -rng.normal(4.8, 1.35, n_red_left * 3)
    red_left_y_candidates = rng.gamma(1.9, 3.7, n_red_left * 3) + 6

    red_right_x_candidates = rng.normal(4.7, 1.35, n_red_right * 3)
    red_right_y_candidates = rng.gamma(2.05, 4.0, n_red_right * 3) + 6

    left_keep = red_left_y_candidates >= 10
    right_keep = red_right_y_candidates >= 10

    red_left_x = red_left_x_candidates[left_keep][:n_red_left]
    red_left_y = red_left_y_candidates[left_keep][:n_red_left]

    red_right_x = red_right_x_candidates[right_keep][:n_red_right]
    red_right_y = red_right_y_candidates[right_keep][:n_red_right]

    # Limit x spread, but do not force y-values to a lower bound.
    red_left_x = np.clip(red_left_x, -9.0, -1.4)
    red_right_x = np.clip(red_right_x, 1.4, 9.0)

    red_left_y = np.clip(red_left_y, None, 24)
    red_right_y = np.clip(red_right_y, None, 34)

    # High right red cluster.
    high_right_x = np.array([4.1, 4.6, 5.2, 5.7, 6.1, 6.6, 7.5, 8.3])
    high_right_y = np.array([37, 46, 47, 31, 48, 29, 41, 20])

    # A few left-side isolated red points.
    high_left_x = np.array([-10.0, -7.9, -6.8, -4.7, -3.4])
    high_left_y = np.array([15, 11, 13, 20, 17])

    red_x = np.concatenate([red_left_x, red_right_x, high_right_x, high_left_x])
    red_y = np.concatenate([red_left_y, red_right_y, high_right_y, high_left_y])

    return black_x, black_y, red_x, red_y