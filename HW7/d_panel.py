import math
from pathlib import Path

import matplotlib.image as mplimg
import numpy as np

import common as c


BASES = ['A', 'C', 'G', 'T']
POSITIONS = list(range(-10, 11))
SPLICE_5 = "5'"
SPLICE_3 = "3'"
DEFAULT_SEQUENCE_FILE = 'BME163_Input_Data_Week5.fasta'

# Keep the color-matching behavior, but without any resize/squeeze logic.
BASE_COLORS = {
    'A': (0.22, 0.78, 0.45),
    'C': (0.32, 0.46, 0.80),
    'G': (0.95, 0.84, 0.38),
    'T': (0.98, 0.06, 0.37),
}


def make_panels(figure):
    panel_5ss = c.add_panel_from_pixels(figure, x=616, y=5151, w=1802, h=900)
    panel_3ss = c.add_panel_from_pixels(figure, x=2701, y=5151, w=1802, h=900)
    return panel_5ss, panel_3ss


def colorize_image(image, rgb_color):
    """
    Use the PNG only as a mask and apply BASE_COLORS.
    No resizing, no squeezing, no width scaling.
    """
    image = np.asarray(image).copy()
    rgb = image[..., :3]
    alpha = image[..., 3].copy()

    # Remove white background.
    white_background = np.all(rgb > 0.95, axis=2)
    alpha[white_background] = 0

    # Keep antialiased edges from the original PNG mask.
    mask_alpha = 1 - np.mean(rgb, axis=2)
    alpha = np.maximum(alpha, np.clip(mask_alpha, 0, 1))

    colored = np.zeros((image.shape[0], image.shape[1], 4), dtype=float)
    colored[..., 0] = rgb_color[0]
    colored[..., 1] = rgb_color[1]
    colored[..., 2] = rgb_color[2]
    colored[..., 3] = alpha

    return colored


def load_base_images():
    return {
        base: colorize_image(mplimg.imread(base + '.png'), BASE_COLORS[base])
        for base in BASES
    }


def read_splice_fasta(seq_file=DEFAULT_SEQUENCE_FILE):
    sequences = {
        SPLICE_5: [],
        SPLICE_3: []
    }

    seq_path = Path(seq_file)

    if not seq_path.exists():
        print(f'WARNING: sequence logo input file not found: {seq_file}')
        return sequences

    name = None
    seq_parts = []

    def add_sequence(sequence_name, sequence):
        if sequence_name.startswith(SPLICE_5):
            sequences[SPLICE_5].append(sequence)
        elif sequence_name.startswith(SPLICE_3):
            sequences[SPLICE_3].append(sequence)

    with open(seq_path) as handle:
        for line in handle:
            line = line.strip()

            if line == '':
                continue

            if line.startswith('>'):
                if name is not None:
                    add_sequence(name, ''.join(seq_parts).upper())

                name = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)

    if name is not None:
        add_sequence(name, ''.join(seq_parts).upper())

    return sequences


def get_information_heights(sequences):
    height_list = []

    for position_index in range(len(POSITIONS)):
        counts = {base: 0 for base in BASES}
        total = 0

        for sequence in sequences:
            if len(sequence) <= position_index:
                continue

            base = sequence[position_index]

            if base in counts:
                counts[base] += 1
                total += 1

        if total == 0:
            height_list.append({base: 0 for base in BASES})
            continue

        frequencies = {
            base: counts[base] / total
            for base in BASES
        }

        entropy = 0

        for base in BASES:
            frequency = frequencies[base]

            if frequency > 0:
                entropy += -frequency * math.log2(frequency)

        error_correction = (1 / math.log(2)) * ((4 - 1) / (2 * total))
        information_content = max(0, 2 - (entropy + error_correction))

        height_list.append({
            base: frequencies[base] * information_content
            for base in BASES
        })

    return height_list


def format_logo_panel(panel, title, show_y_axis=True):
    panel.set_xlim(-10, 10)
    panel.set_ylim(0, 2)

    panel.set_xticks([-10, -5, 0, 5, 10])
    panel.set_xticklabels(['-10', '-5', '0', '5', '10'])

    panel.set_yticks([0, 1, 2])
    panel.set_title(title)
    panel.set_xlabel('Distance to\nSplice Site')

    if show_y_axis:
        panel.set_ylabel('Bits')
        panel.yaxis.set_label_coords(-0.150, 0.485)
    else:
        panel.set_yticklabels([])
        panel.tick_params(axis='y', length=0)

    panel.axvline(
        0,
        color='black',
        linewidth=c.px2pt(3),
        zorder=1
    )

    for spine in panel.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(c.px2pt(c.PANEL_BORDER_PX))


def render_panel(panel_5ss, panel_3ss, seq_file=DEFAULT_SEQUENCE_FILE):
    image_dict = load_base_images()
    sequences = read_splice_fasta(seq_file)

    panel_data = [
        (panel_5ss, get_information_heights(sequences[SPLICE_5]), "5'SS", True),
        (panel_3ss, get_information_heights(sequences[SPLICE_3]), "3'SS", False),
    ]

    for panel, heights, title, show_y_axis in panel_data:
        for index, position in enumerate(POSITIONS):
            y_bottom = 0

            sorted_bases = sorted(
                BASES,
                key=lambda base: (heights[index][base], base)
            )

            for base in sorted_bases:
                height = heights[index][base]

                if height <= 0:
                    continue

                panel.imshow(
                    image_dict[base],
                    extent=[position, position + 1, y_bottom, y_bottom + height],
                    aspect='auto',
                    interpolation='nearest',
                    zorder=3
                )

                y_bottom += height

        format_logo_panel(panel, title, show_y_axis=show_y_axis)
