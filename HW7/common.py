import matplotlib.pyplot as plt

# Properties -> Image Details
OUTPUT_WIDTH_PX = 4686
OUTPUT_HEIGHT_PX = 6602
OUTPUT_DPI = 1200 # DPI means dots per inch. 
                  # DPI controls how many pixels are used for every inch of the figure.

# Panel A log10 axis window.
PANEL_A_AXIS_MIN = -1
PANEL_A_AXIS_SIZE = 6.2
PANEL_A_AXIS_MAX = PANEL_A_AXIS_MIN + PANEL_A_AXIS_SIZE

# Histogram bar count for top/left marginal panels.
PANEL_A_HIST_BARS = 30

# Main panel pixel dimensions. These must match panel_main in make_panels().
PANEL_A_MAIN_WIDTH_PX = 1202
PANEL_A_MAIN_HEIGHT_PX = 1200

# Low-count/start-marker position control.
LOW_COUNT_START_X_SHIFT_PX = -20
LOW_COUNT_START_Y_SHIFT_PX = -10

# Placeholder / panel border widths in output pixels.
PANEL_BORDER_PX = 13
HISTOGRAM_BORDER_PX = 2

# Marker size in pixels
MARKER_SIZE_PX = 26

def px2pt(px):
    """Convert pixel width to Matplotlib points."""
    return px * 72 / OUTPUT_DPI # 1 inch = 72 points


def add_label_from_pixels(figure, label, x, y, font_px=200):
    """Add a figure-level label using top-left pixel coordinates."""
    figure.text(
        x / OUTPUT_WIDTH_PX,
        1 - (y / OUTPUT_HEIGHT_PX),
        label,
        fontsize=px2pt(font_px),
        ha='left',
        va='top'
    )


def add_panel_from_pixels(figure, x, y, w, h):
    """Create an axes panel from top-left pixel coordinates."""
    left = x / OUTPUT_WIDTH_PX
    bottom = (OUTPUT_HEIGHT_PX - y - h) / OUTPUT_HEIGHT_PX
    width = w / OUTPUT_WIDTH_PX
    height = h / OUTPUT_HEIGHT_PX

    return plt.axes([left, bottom, width, height])

# Remember to use 'BME163' as your style sheet. Do not use an absolute path.
plt.style.use('BME163')

# Convert BME163.mplstyle point values to preserve pixel appearance across DPI changes:
#   px = pt * dpi / 72

for name in ['xtick.major.width', 'ytick.major.width']:
    plt.rcParams[name] = px2pt(12.5) # 0.75

for name in ['xtick.major.size', 'ytick.major.size']:
    plt.rcParams[name] = px2pt(33.3) # 2pt

for name in ['xtick.major.pad', 'ytick.major.pad', 'xtick.minor.pad', 'ytick.minor.pad']:
    plt.rcParams[name] = px2pt(33.3) # 2pt

for name in ['font.size', 'xtick.labelsize', 'ytick.labelsize']:
    plt.rcParams[name] = px2pt(133.4) # 8pt

plt.rcParams['axes.titlepad'] = px2pt(100) # 6pt
plt.rcParams['axes.labelpad'] = px2pt(66.66) # 4pt