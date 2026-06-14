from Gofman_Benjamin_BME163_Assignment_Final import *

"""
Extra-credit layout:
- add 1 inch at the bottom
- keep original 4 panels same size and spacing
- shift original 4 panels up by exactly 1 inch
"""
extra_offset = 1.0

# lecture10.py and my_functions.py. Create the two sequence-logo panels using the assignment figure dimensions.
def make_panels(figureWidth, figureHeight):

    plt.figure(figsize=(figureWidth,figureHeight))

    panel0 = plt.axes([0.1/figureWidth, (0.1 + extra_offset)/figureHeight, 4/figureWidth, 0.4/figureHeight],frameon=True)
    panel1 = plt.axes([0.1/figureWidth, (0.5 + extra_offset)/figureHeight, 4/figureWidth, 1.5/figureHeight],frameon=True)
    panel2 = plt.axes([0.1/figureWidth, (2.2 + extra_offset)/figureHeight, 4/figureWidth, 1.5/figureHeight],frameon=True)
    panel3 = plt.axes([0.1/figureWidth, (3.9 + extra_offset)/figureHeight, 4/figureWidth, 1.5/figureHeight],frameon=True)

    panel_extra = plt.axes([0.1/figureWidth, 0.2/figureHeight, 4/figureWidth, 0.7/figureHeight], frameon=True)

    return (panel0, panel1, panel2, panel3, panel_extra)

def plot_extra_intron_lengths_panel(panel, records):
    """
    Extra credit 2: IntronLengths.
    Uses PSL2 reads and measures gaps between consecutive alignment blocks.
    """
    intron_lengths = []

    for record in records:
        blocks = record['blocks']
        for block_index in range(len(blocks) - 1):
            intron_start = blocks[block_index][1]
            intron_end = blocks[block_index + 1][0]
            intron_length = intron_end - intron_start

            if intron_length > 0:
                intron_lengths.append(intron_length)

    panel.hist(
        intron_lengths,
        bins=40,
        color=PANEL3_4_BLUE,
        edgecolor='black',
        linewidth=0.25
    )

    panel.set_xlabel('Intron length (bp)')
    panel.xaxis.set_label_position('top')

    panel.set_ylabel('# introns')  
    panel.yaxis.set_label_position("right")
    panel.yaxis.tick_right()

def main():
    parser = runArgParser()
    args = parser.parse_args()
    outFile = args.outFile
    if outFile is None:
        outFile = parser.prog.split('.')[0] + '.png'

    # Create the four panels plus one extra-credit panel.
    panels = make_panels(figureWidth, figureHeight + extra_offset)

    # Separate the original assignment panels from the extra-credit panel.
    panels, panel_extra = panels[0:4], panels[-1]

    # Render the panels and keep the parsed records.
    psl1_records, psl2_records, gtf_records = render_panels(args, panels)

    # Render extra-credit panel 2: IntronLengths.
    plot_extra_intron_lengths_panel(panel_extra, psl2_records)

    # - Save your final submission in 2400 dpi.
    plt.savefig(outFile, dpi=2400)

if __name__ == "__main__":
    main()
