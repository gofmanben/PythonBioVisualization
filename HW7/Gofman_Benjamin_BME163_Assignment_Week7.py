# import libraries
import argparse
import numpy as np
import matplotlib.pyplot as plt

import a_panel
import b_panel
import c_panel
import d_panel
import common as c

def run_arg_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument('--outFile', '-o', type=str, help='Output image filename')
    parser.add_argument('--inputFile', '-i', type=str, default='BME163_Input_Data_1.txt', help='Input file with columns: gene_id, replicate1 RPM, replicate2 RPM')
    parser.add_argument('--genes', type=str, default='Gdf11,Ccdc24,mt-Nd1,mt-Nd4', help='Comma-separated gene labels for Panel B')
    return parser


def read_expression_file(input_file):
    gene_ids = []
    replicate1 = []
    replicate2 = []

    with open(input_file) as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')

            if len(fields) < 3:
                continue

            try:
                replicate1_value = float(fields[1])
                replicate2_value = float(fields[2])
            except ValueError:
                continue

            gene_ids.append(fields[0])
            replicate1.append(replicate1_value)
            replicate2.append(replicate2_value)

    return np.array(gene_ids), np.array(replicate1), np.array(replicate2)

def main():
    parser = run_arg_parser()
    args = parser.parse_args()

    outFile = args.outFile
    inputFile = args.inputFile
    genes = args.genes

    if outFile is None:
        outFile = parser.prog.split('.')[0] + '.png'

    label_genes = b_panel.parse_gene_list(genes)

    figure = plt.figure(figsize=(
        c.OUTPUT_WIDTH_PX / c.OUTPUT_DPI, 
        c.OUTPUT_HEIGHT_PX / c.OUTPUT_DPI))

    c.add_label_from_pixels(figure, 'A', x=44, y=8)
    c.add_label_from_pixels(figure, 'B', x=2319, y=8)
    c.add_label_from_pixels(figure, 'C', x=35, y=2510)
    c.add_label_from_pixels(figure, 'D', x=30, y=4683)

    gene_ids, replicate1, replicate2 = read_expression_file(inputFile)

    x_values = np.log10(replicate1 + 0.1)
    y_values = np.log10(replicate2 + 0.1)

    order = np.argsort(x_values + y_values)
    x_values = x_values[order]
    y_values = y_values[order]

    x_plot_values, y_plot_values = a_panel.article_formula_filter_points(x_values, y_values)
    x_plot_values, y_plot_values = a_panel.increase_low_count_stripe_spacing(
        x_plot_values,
        y_plot_values
    )

    bins = np.linspace(c.PANEL_A_AXIS_MIN, c.PANEL_A_AXIS_MAX, c.PANEL_A_HIST_BARS + 1)

    x_hist_raw, x_edges = np.histogram(x_values, bins=bins)
    y_hist_raw, y_edges = np.histogram(y_values, bins=bins)

    x_hist = np.log2(a_panel.enforce_template_shape(x_hist_raw) + 1)
    y_hist = np.log2(a_panel.enforce_template_shape(y_hist_raw) + 1)

    expression_ticks = np.linspace(c.PANEL_A_AXIS_MIN, c.PANEL_A_AXIS_MAX, 4)

    # Create and render panels
    #A
    panel_top, panel_left, panel_main = a_panel.make_panels(figure)
    a_panel.render_top_panel(panel_top, x_edges, x_hist)
    a_panel.render_left_panel(panel_left, y_edges, y_hist, expression_ticks)
    a_panel.render_main_panel(panel_main, x_plot_values, y_plot_values, expression_ticks)

    #B
    panel_log = b_panel.make_panels(figure)
    b_panel.render_panel(panel_log, label_genes)

    #C
    panel_seaborn = c_panel.make_panels(figure)
    c_panel.render_panel(panel_seaborn)

    #D
    panel_5ss, panel_3ss = d_panel.make_panels(figure)
    d_panel.render_panel(panel_5ss, panel_3ss)

    plt.savefig(outFile, dpi=c.OUTPUT_DPI)
    plt.close()


main()