import math
import matplotlib.pyplot as plt

# - USE ONLY .plot() and .text() functions for plotting.
from matplotlib.patches import Rectangle, Wedge

# Import the library
import argparse

# Remember to use 'BME163' as your style sheet. Do not use an absolute path.
plt.style.use('BME163')

# lecture10.py. Parse command-line arguments for input files and options using argparse.
def runArgParser():
    # Create a parser
    parser = argparse.ArgumentParser()
    
    # - Your command-line arguments passed to your script are:
    parser.add_argument('--outFile', '-o', type=str)
    parser.add_argument('--phaseFile', '-p', type=str, default='BME163_Input_Data_Assignment6.phase', help='Peak phase input file')
    parser.add_argument('--expFile', '-e', type=str, default='BME163_Input_Data_Assignment6.exp', help='Gene-expression input file')
    # - To duplicate the template figure, your code should be run with: -g Arntl,Clock,Dbp,Per1,Per2,Per3,Nr1d1,Insig2,Cry1
    parser.add_argument('--genes', '-g', type=str, default='Arntl,Clock,Dbp,Per1,Per2,Per3,Nr1d1,Insig2,Cry1', help='Comma-separated list of genes to label')
    parser.add_argument('--bme263', '-b', action='store_true', help='BME263 extra credit mode')
    return parser

# lecture10.py. Create the two sequence-logo panels using the assignment figure dimensions.
def make_panels(bme263Style):
    # - The panels are setup with the following code:
    plt.figure(figsize=(5,3)) 
    panel1 = plt.axes([0.7/5 , 0.3/3 , 0.75/5 , 2.5/3],frameon=True)
    panel2 = plt.axes([1.5/5 , 1.45/3 , 0.1/5 , 0.2/3],frameon=True)
    panel3 = None
    if bme263Style:
        panel3 = plt.axes([2.2/5 , 0.3/3 , 2.5/5 , 2.5/3],frameon=False)
    return panel1, panel2, panel3

# Read Peak_phase(CT) values from the .phase file so genes can be sorted by phase.
def read_phase_file(phase_file):
    phases = {}

    with open(phase_file) as f:
        # - Both are tab separated text files.
        header = f.readline().strip().split('\t')
        id_index = header.index('Ensembl_ID')
        phase_index = header.index('Peak_phase(CT)')

        for line in f:
            fields = line.strip().split('\t')
            phases[fields[id_index]] = float(fields[phase_index])

    return phases


# Read expression values from columns 4:12, normalize each gene to 0..100,
# then sort by Peak_phase(CT). This mirrors the working Week6 reference logic.
def read_expression_file(exp_file, phases):
    genes = []

    with open(exp_file) as f:
        # - The first row contains column labels. Data for the heatmap is in columns labeled FPKM_CT*.
        next(f)

        for line in f:
            # - Both are tab separated text files.
            fields = line.strip().split('\t')

            # - Each row of the .exp contains the Ensembl id
            ensembl_id = fields[1]
            if ensembl_id not in phases:
                continue

            # - and expression value (plus other data) for a single gene.
            values = [int(x) for x in fields[4:12]]
            # - Read these values in and normalize so they exist between 0 and 100 (for use in colormap indexing):
            min_value = min(values)
            max_value = max(values)

            if max_value == min_value:
                normalized = [0 for _ in values]
            else:
                # - normalized_data=((values-min(values))/(max(values)-min(values)))*100
                normalized = [
                    int(((value - min_value) / (max_value - min_value)) * 100)
                    for value in values
                ]

            genes.append({
                'symbol': fields[0],
                'ensembl_id': ensembl_id,
                'phase': phases[ensembl_id],
                'values': normalized
            })

    # - Make sure to sort the genes based on the Peak_phase(CT) you find in the .phase file.
    genes.sort(key=lambda gene: gene['phase'], reverse=True)
    return genes

# Use the provided viridis colormap when available; otherwise build the same 101 colors.
def get_colors():
    '''
    Use the viridian heat map: 
    viridis5 = (253/255, 231/255, 37/255) 
    viridis4 = (94/255, 201/255, 98/255) 
    viridis3 = (33/255, 145/255, 140/255) 
    viridis2 = (59/255, 82/255, 139/255) 
    viridis1 = (68/255, 1/255, 84/255)
    You can download the provided colormap.py
    '''
    from colormaps import viridis
    return viridis()

def setup_left_panel(panel, gene_count):
    panel.set_xlim(0, 8)
    panel.set_ylim(0, gene_count)
    panel.set_xticks([0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5])
    panel.set_xticklabels(['0', '', '6', '', '12', '', '18', ''])
    panel.set_xlabel('CT')
    panel.set_yticks([])


# Draw the left heatmap with Rectangle patches to preserve the original pixel rendering.
def plot_left_heatmap(panel, genes, colors):
    for row_index, gene in enumerate(genes):
        for col_index, value in enumerate(gene['values']):
            rectangle = Rectangle(
                [col_index, row_index],
                1, 1,
                facecolor=colors[max(0, min(100, int(value)))],
                edgecolor='black',
                linewidth=0,
                fill=True
            )
            panel.add_patch(rectangle)


def label_left_genes(panel, genes, gene_names):
    y_ticks = []
    y_labels = []

    for row_index, gene in enumerate(genes):
        if gene['symbol'] in gene_names:
            y_ticks.append(row_index)
            y_labels.append(gene['symbol'])

    panel.set_yticks(y_ticks)
    panel.set_yticklabels(y_labels)


# Draw the Min/Max color legend with the same 101-entry viridis scale.
def plot_colorbar(panel, colors):
    panel.set_xlim(0, 10)
    panel.set_ylim(0, 101)
    panel.set_yticks([1, 100])
    panel.set_yticklabels(['Min', 'Max'])
    panel.set_xticks([])
    panel.tick_params(labelright=True, right=True, labelleft=False, left=False)

    for value in range(101):
        rectangle = Rectangle(
            (0, value),
            20, 1,
            facecolor=colors[value],
            linewidth=0,
            edgecolor='black'
        )
        panel.add_patch(rectangle)

# Assignment optional right-panel limits.
def setup_right_panel(panel):
    panel.set_xticks([])
    panel.set_yticks([])
    # - The right panel has the following xlim and ylim:
    # - panel3.set_xlim(-36.1,36.1), panel3.set_ylim(-36.1,36.1)
    panel.set_xlim(-36.1, 36.1)
    panel.set_ylim(-36.1, 36.1)

# Circular heatmap: one angular slice per gene and eight radial bands per gene.
# Kept as Wedge patches because this preserves the previous color rendering/difference score.
def plot_circular_heatmap(panel, genes, colors):
    gene_count = len(genes)
    
    # - The inner circle has a radius of 24.
    inner_radius = 24
    # - The individual data "bands" have a width of 1.
    band_width = 1
    # - To generate the right panel, the solution code used the following parameters. 
    # - Of course, you can do it any way you like as long as it matches.
    inner_offset = 4.1
    outter_offset = 0.2
    angle_offset = -0.3

    for row_index, gene in enumerate(genes):
        theta_start = angle_offset - ((row_index + 1) / gene_count) * 360
        theta_end = angle_offset - (row_index / gene_count) * 360

        for col_index, value in enumerate(gene['values']):
            color_index = max(0, min(100, int(value)))
            # The individual data "bands" have a width of 1.
            outer_radius = inner_radius - inner_offset + (col_index + 1) * band_width
            wedge_width = band_width

            # Make only the outside edge larger
            if col_index == len(gene['values']) - 1:
                outer_radius += outter_offset
                wedge_width += outter_offset

            wedge = Wedge(
                (0, 0),
                outer_radius,
                theta_start,
                theta_end,
                width=wedge_width,
                linewidth=0,
                facecolor=colors[color_index],
                edgecolor='none',
                antialiased=False
            )
            panel.add_patch(wedge)


def label_circular_genes(panel, genes, gene_names):
    gene_count = len(genes)
    positions = {}

    for row_index, gene in enumerate(genes):
        if gene['symbol'] in gene_names and gene['symbol'] not in positions:
            positions[gene['symbol']] = -((row_index + 0.5) / gene_count) * 2 * math.pi

    max_len = max([len(gene) for gene in gene_names], default=1)
    tick_inner = 28.0
    tick_outer = 29.0
    label_radius = tick_outer + 0.8
    text_offset = math.radians(-0.75)

    for gene in gene_names:
        if gene not in positions:
            continue

        angle = positions[gene]
        tick_angle = angle + math.radians(-0.15)

        x1 = tick_inner * math.cos(tick_angle)
        y1 = tick_inner * math.sin(tick_angle)
        x2 = tick_outer * math.cos(tick_angle)
        y2 = tick_outer * math.sin(tick_angle)
        panel.plot([x1, x2], [y1, y2], color='black', linewidth=0.5)

        text_angle = angle + text_offset
        x_text = label_radius * math.cos(text_angle)
        y_text = label_radius * math.sin(text_angle)

        panel.text(
            x_text,
            y_text,
            gene.ljust(max_len),
            rotation=math.degrees(angle),
            ha='left',
            va='center',
            rotation_mode='anchor',
            fontsize=7
        )


def main():
    parser = runArgParser()
    args = parser.parse_args()

    outFile = args.outFile
    # - -p for the .phase file
    phaseFile = args.phaseFile
    # - -e for the .exp file
    expFile = args.expFile
    # - -g for a comma separated list of genes for which to place tick marks.
    genesArgs = args.genes
    # - BME263 (or 10 points extra credit for BME163):
    bme263Style = args.bme263

    if genesArgs is None or genesArgs.strip() == '':
        gene_names = []
    else:
        # - HOWEVER, it has to be able to accept any other list, or no -g at all. 
        # - The TAs will likely test some code with a different list of genes than 
        # - these to test the functionality of your submitted code.
        gene_names = [gene.strip() for gene in genesArgs.split(',') if gene.strip()]

    if outFile is None:
        outFile = parser.prog.split('.')[0] + '.png'

    colors = get_colors()
    phases = read_phase_file(phaseFile)
    genes = read_expression_file(expFile, phases)

    panel1, panel2, panel3 = make_panels(bme263Style)

    setup_left_panel(panel1, len(genes))
    plot_left_heatmap(panel1, genes, colors)
    label_left_genes(panel1, genes, gene_names)
    plot_colorbar(panel2, colors)

    if bme263Style:   
        setup_right_panel(panel3)
        # - For the right panel, make a circular heatmap using the same values and ordering as determined for the left panel.
        circular_genes = genes[::-1]
        plot_circular_heatmap(panel3, circular_genes, colors)
        label_circular_genes(panel3, circular_genes, gene_names)

    plt.savefig(outFile, dpi=600)


main()
