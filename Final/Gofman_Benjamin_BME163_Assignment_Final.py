import matplotlib.pyplot as plt
import matplotlib.patches as mplpatches

# Import the library
import argparse

# Remember to use 'BME163' as your style sheet. Do not use an absolute path.
plt.style.use('BME163')

# - Figure size: 5'' wide and 6'' high.
figureWidth  = 5
figureHeight = 6

# - For colors, rectangle line width (only use rectangles) and how reads are sorted for each panel:
# - 2nd: iOrange=(230/255,87/255,43/255), sorted by end
PANEL2_ORANGE = (230 / 255, 87 / 255, 43 / 255)
# - 3rd and 4th: iBlue=(88/255,85/255,120/255), 0.05, sorted by start
PANEL3_4_BLUE = (88 / 255, 85 / 255, 120 / 255)
# - top: 'Grey', 0.25, sorted by start
PANEL1_GREY = 'Grey'

# - For all panels, use a height of 0.05 for the long thin connecting rectangle.
PANEL_HEIGHT = 0.05

# lecture10.py and later lectures. Parse command-line arguments for input files and options using argparse.
def runArgParser():
    parser = argparse.ArgumentParser()
    parser.add_argument('-o', '--outFile', type=str, help='output PNG file')
    parser.add_argument('-f1', '--pslFile1', type=str, default='BME163_Input_Data_Final_1.psl',
                        help='PSL (BLAT alignment format) file with alignment records for dataset 1')
    parser.add_argument('-f2', '--pslFile2', type=str, default='BME163_Input_Data_Final_2.psl',
                        help='PSL (BLAT alignment format) file with alignment records for dataset 2')
    parser.add_argument('-g', '--gtfFile', type=str, default='gencode.vM12.annotation.gtf',
                        help='GTF (Gene Transfer Format) file with gene/transcript annotations')
    parser.add_argument('-c', '--coordinates', type=str, default='chr7:45232000-45241000',
                        help='Genomic coordinates in the format chr:start-end')
    return parser

# lecture10.py and later lectures. Create the two sequence-logo panels using the assignment figure dimensions.
def make_panels(figureWidth, figureHeight):

    plt.figure(figsize=(figureWidth,figureHeight))

    panel0 = plt.axes([0.1/figureWidth, 0.1/figureHeight , 4/figureWidth , 0.4/figureHeight],frameon=True)
    panel1 = plt.axes([0.1/figureWidth, 0.5/figureHeight , 4/figureWidth , 1.5/figureHeight],frameon=True)
    panel2 = plt.axes([0.1/figureWidth, 2.2/figureHeight , 4/figureWidth , 1.5/figureHeight],frameon=True)
    panel3 = plt.axes([0.1/figureWidth, 3.9/figureHeight , 4/figureWidth , 1.5/figureHeight],frameon=True)

    return (panel0, panel1, panel2, panel3)

# - You will be given a region of interest (ROI) in the mouse genome that contains a gene locus and will display transcripts, full or partial, 
# - that intersect with this ROI. To match the template, the coordinates of the ROI are:
def parseGtfFile(gtf_file, chromosome, left, right):
    """
    Parameters:
    - chromosome: chr7
    - left: 45232000
    - right: 45241000
    - gtf_file: gencode.vM12.annotation.gtf
    """
    transcripts = {}

    with open(gtf_file) as f:
        for line in f: # 'chr7\tHAVANA\ttranscript\t45215753\t45233644\t.\t+\t.\tgene_id "ENSMUSG00000030796.17"; transcript_id "ENSMUST00000033060.13"; gene_type "protein_coding"; gene_name "Tead2"; transcript_type "protein_coding"; transcript_name "Tead2-001"; level 2; protein_id "ENSMUSP00000033060.6"; transcript_support_level "1"; tag "NAGNAG_splice_site"; tag "basic"; tag "appris_principal_1"; tag "CCDS"; ccdsid "CCDS21236.1"; havana_gene "OTTMUSG00000025380.3"; havana_transcript "OTTMUST00000062478.2";\n'
            if line.startswith('#'):
                continue

            fields = line.rstrip('\n').split('\t')
            # my_functions.py/parseGtfFile: if len(fields) < 9:
            if len(fields) < 9 or fields[0] != chromosome:
                continue

            feature_type = fields[2] # 'transcript'
            if feature_type not in ['transcript', 'exon', 'CDS']:
                continue

            # my_functions.py/parseGtfFile also converts GTF blockStart with -1 before plotting/filtering.
            # GTF starts are 1-based, so subtract 1 to use 0-based half-open coordinates.
            start = int(fields[3]) - 1 # '45215753'
            end = int(fields[4]) # '45233644'

            # overlap test as genomicOverlap() in my_functions.py.
            if not (start < right and end > left):
                continue

            # Parse the 9th GTF column into a dictionary of attributes. See parseGtfFile in my_functions.py
            attributes = {}
            attribute_text = fields[8] # 'gene_id "ENSMUSG00000030796.17"; transcript_id "ENSMUST00000033060.13"; gene_type "protein_coding"; gene_name "Tead2"; transcript_type "protein_coding"; transcript_name "Tead2-001"; level 2; protein_id "ENSMUSP00000033060.6"; transcript_support_level "1"; tag "NAGNAG_splice_site"; tag "basic"; tag "appris_principal_1"; tag "CCDS"; ccdsid "CCDS21236.1"; havana_gene "OTTMUSG00000025380.3"; havana_transcript "OTTMUST00000062478.2";'
            for item in attribute_text.split(';'):
                item = item.strip()
                if item == '':
                    continue
                parts = item.split(' ', 1)
                if len(parts) == 2:
                    attributes[parts[0]] = parts[1].replace('"', '').strip()

            transcript_id = attributes.get('transcript_id') # 'ENSMUST00000033060.13'
            if transcript_id is None:
                continue

            if transcript_id not in transcripts:
                transcripts[transcript_id] = {'start': None, 'end': None, 'exon': [], 'CDS': []}

            clipped_start = max(start, left) # 45232000
            clipped_end = min(end, right)    # 45233644
            if feature_type == 'transcript':
                transcripts[transcript_id]['start'] = clipped_start
                transcripts[transcript_id]['end'] = clipped_end
            else:
                transcripts[transcript_id][feature_type].append((clipped_start, clipped_end))

        records = []
        for transcript_id, features in transcripts.items():
            blocks = features['exon'] + features['CDS'] # [(45232182, 45232335), (45232814, 45233644), (45232182, 45232335), (45232814, 45232925)]
            # parseGtfFile/my_functions.py: if blockType == 'exon' or blockType == 'CDS':
            if len(blocks) == 0:
                continue

            # Some records may have only exon/CDS lines inside the ROI, so infer the span.
            transcript_start = features['start'] if features['start'] is not None else min(block[0] for block in blocks) # 45232000
            transcript_end = features['end'] if features['end'] is not None else max(block[1] for block in blocks)       # 45233644

            records.append({
                'name': transcript_id,             # 'ENSMUST00000033060.13'
                'start': transcript_start,         # 45232000
                'end': transcript_end,             # 45233644
                'exons': sorted(features['exon']), # [(45232182, 45232335), (45232814, 45233644)]
                'cds': sorted(features['CDS'])     # [(45232182, 45232335), (45232814, 45232925)]
            })

    return records

# Read PSL alignments and keep only clipped blocks that overlap the ROI.
def parsePslFile(psl_file, chrom, left, right):
    """
    Parameters:
    - chrom: chr7
    - left: 45232000
    - right: 45241000
    - psl_file: BME163_Input_Data_Final_1.psl or BME163_Input_Data_Final_2.psl
    """
    records = []

    with open(psl_file, 'rt') as f:
        for line in f: # '1144\t6\t0\t0\t15\t30\t30\t4049\t-\t84b40457-7eda-4586-b194-6753baf3e388_Basecall_2D_2d_p_p_p_p\t1188\t7\t1187\tchr7\t145441459\t45233611\t45238810\t37\t8,7,59,6,9,42,20,16,49,17,27,51,26,42,38,27,27,114,24,43,40,7,43,8,10,41,24,21,13,9,18,57,47,21,48,71,20,\t1,9,17,76,82,91,133,154,170,220,238,267,318,344,386,424,451,480,596,620,663,707,717,760,768,779,821,845,866,879,888,906,963,1011,1033,1084,1161,\t45233611,45233631,45233641,45233701,...
            fields = line.rstrip('\n').split('\t')
            # parsePslFile/my_functions.py:  if len(fields) < 21:
            if len(fields) < 21:
                continue # Skip malformed lines that don't include all required fields

            # PSL target fields match parsePSL() in my_functions.py: tName=13, tStart=15, tEnd=16.
            target_chrom = fields[13]      # 'chr7'
            target_start = int(fields[15]) # 45233611
            target_end = int(fields[16])   # 45238810
            if target_chrom != chrom or not (target_start < right and target_end > left):
                continue

            # blockSizes comes from PSL column 18 and tStarts from column 20 in parsePSL()/my_functions.py.
            block_sizes = [int(x) for x in fields[18].rstrip(',').split(',') if x != ''] # '8,7,59,6,9,42,20,16,49,17,27,51,26,42,38,27,27,114,24,43,40,7,43,8,10,41,24,21,13,9,18,57,47,21,48,71,20,'
            target_starts = [int(x) for x in fields[20].rstrip(',').split(',') if x != ''] # '45233611,45233631,45233641,45233701,45233708,45233718,45233761,45233784,45233801,45233850,45233870,45233900,45233952,45234683,45234728,45235406,45235434,45235461,45235575,45235600,45236114,45236154,45236166,45236211,45237001,45237011,45237052,45237159,45237181,45237197,45237207,45237227,45238499,45238549,45238659,45238711,45238790,'

            blocks = []
            for block_start, block_size in zip(target_starts, block_sizes):
                block_end = block_start + block_size # 45233619
                if not (block_end <= left or block_start >= right):
                    clipped_start = max(block_start, left) # 45233611
                    clipped_end = min(block_end, right)    # 45233619
                    blocks.append((clipped_start, clipped_end))

            if len(blocks) > 0:
                records.append({
                    'start': min(block[0] for block in blocks), # 45233611
                    'end': max(block[1] for block in blocks),   # 45238810
                    'blocks': sorted(blocks) # [(45233611, 45233619), (45233631, 45233638), (45233641, 45233700), (45233701, 45233707), (45233708, 45233717), (45233718, 45233760), (45233761, 45233781), (45233784, 45233800), (45233801, 45233850), (45233850, 45233867), (45233870, 45233897), (45233900, 45233951), (45233952, 45233978), (45234683, 45234725), (45234728, 45234766), ...
                })

    return records

# This replaces the stackLevel idea in my_functions.py plotGenomeThings() with automatic row placement.
# Row assignment and drawing functions. These are shared between the GTF and PSL panels since they have the same layout requirements.
def assign_rows(sorted_records):
    row_ends = []
    stacked = []

    for record in sorted_records:
        placed = False
        for row_index, row_end in enumerate(row_ends):
            if record['start'] > row_end:
                row_ends[row_index] = record['end']
                stacked.append((record, row_index))
                placed = True
                break

        if not placed:
            row_ends.append(record['end'])
            stacked.append((record, len(row_ends) - 1))

    return stacked, len(row_ends)

# Rectangle drawing follows my_functions.py plotGenomeThings() using mplpatches.Rectangle() + panel.add_patch().
# Draw one rectangle in ROI-relative coordinates. 
# GTF rectangles need a black edge and the small x/width adjustment to match the template. PSL rectangles have no edge.
def draw_rectangle(panel, x, y_center, width, height, color, roi_start):
    is_gtf = color == PANEL1_GREY
    x_offset = 1 if is_gtf else 0
    width_offset = -1 if is_gtf else 0
    edgecolor = 'black' if is_gtf else 'none'

    rectangle = mplpatches.Rectangle(
        (x - roi_start + x_offset, y_center - height / 2),
        width + width_offset,
        height,
        facecolor=color,
        edgecolor=edgecolor,
        linewidth=0.25
    )
    panel.add_patch(rectangle)

# This extends my_functions.py plotGenomeThings() by drawing exon and CDS blocks with different heights.
# - For the gtf file, exon rectangles have height 0.25, and CDS rectangles have height of 0.5
def plot_gtf_panel(panel, transcripts, color, roi_start, height=0.25):
    stacked_transcripts, row_count = assign_rows(transcripts)

    for transcript, row in stacked_transcripts:
        # - For each of the panels increment y-positions for each line by 1.
        y = row + 1

        # Thin transcript connector.
        draw_rectangle(panel, transcript['start'], y, transcript['end'] - transcript['start'], PANEL_HEIGHT, color, roi_start)

        # - exon rectangles have height 0.25
        for exon_start, exon_end in transcript['exons']:
            draw_rectangle(panel, exon_start, y, exon_end - exon_start, height, color, roi_start)

        # - CDS rectangles have height of 0.5
        for cds_start, cds_end in transcript['cds']:
            draw_rectangle(panel, cds_start, y, cds_end - cds_start, 0.5, color, roi_start)

    return row_count

# PSL plotting follows plotGenomeThings() connector/block rectangle logic from my_functions.py.
def plot_psl_panel(panel, records, color, roi_start, height, intron_only=False):
    """
    Parameters:
    - panel: Matplotlib axis where rectangles are drawn.
    - records: List of PSL records, each containing:
            ('start'  → read start, 'end' → read end, 'blocks' → list of aligned segments)
    - color: Color used for both blocks and connectors.
    - roi_start: Used to convert genomic coordinates into panel-relative coordinates.
    - height: Controls how connectors are drawn.
    - intron_only: If True, draw connectors only between blocks (introns) instead of across the full read span.
    """
    stacked_records, row_count = assign_rows(records)

    for record, row in stacked_records:
        # - For each of the panels increment y-positions for each line by 1.
        y = row + 1

        if intron_only: # draw connectors BETWEEN blocks
            blocks = record['blocks']
            # Draw only the thin connector rectangles in the gaps between PSL blocks.
            for block_index in range(len(blocks) - 1):
                left_end = blocks[block_index][1]
                right_start = blocks[block_index + 1][0]
                gap_width = right_start - left_end
                if gap_width > 0:
                    draw_rectangle(panel, left_end, y, gap_width, height, color, roi_start)

        else:  # draw full-length connector from read start to end
            draw_rectangle(panel, record['start'], y, record['end'] - record['start'], height, color, roi_start)

        for block_start, block_end in record['blocks']: 
            # - The blocks in the psl files have a height of 0.5
            draw_rectangle(panel, block_start, y, block_end - block_start, 0.5, color, roi_start)

    return row_count

# Plot the bottom read-coverage histogram using 1 bp bins.
def plot_coverage_panel(panel, records, color, roi_start, roi_end):
    # Calculate 1 bp coverage bins from PSL blocks.
    coverage = [0] * (roi_end - roi_start)
    for record in records:
        for block_start, block_end in record['blocks']:
            clipped_start = max(block_start, roi_start)
            clipped_end = min(block_end, roi_end)
            for position in range(clipped_start, clipped_end + 1):
                coverage[position - roi_start] += 1

    x_values = list(range(roi_end - roi_start))
    y_values = [-value for value in coverage]
    panel.bar(x_values, y_values, width=1, align='edge', color=color, edgecolor='none', linewidth=0)
    return max(coverage) if len(coverage) > 0 and max(coverage) > 0 else 1

# Render the original four assignment panels, return the ROI and parsed records
def render_panels(args, panels):
    # Access the values stored in the variables
    pslFile1 = args.pslFile1
    pslFile2 = args.pslFile2
    gtfFile = args.gtfFile
    coordinates = args.coordinates

    panel0, panel1, panel2, panel3 = panels

    # Convert chr:start-end text into chromosome, left coordinate, right coordinate.
    chrom, region = coordinates.split(':') # -c chr7:45232000-45241000
    roi_start, roi_end = map(int, region.split('-'))

    # Read and sort once here. Python sorting is stable, so equal keys keep file order.
    psl1_records = parsePslFile(pslFile1, chrom, roi_start, roi_end)
    psl2_records = parsePslFile(pslFile2, chrom, roi_start, roi_end)
    gtf_records = parseGtfFile(gtfFile, chrom, roi_start, roi_end)

    # - top: 'Grey', 0.25, sorted by start
    gtf_records = sorted(gtf_records, key=lambda record: record['start'])
    rows3 = plot_gtf_panel(panel3, gtf_records, PANEL1_GREY, roi_start, 0.25)

    # - 2nd: iOrange=(230/255,87/255,43/255), sorted by end
    psl1_records = sorted(psl1_records, key=lambda record: (record['end'], record['start']))
    rows2 = plot_psl_panel(panel2, psl1_records, PANEL2_ORANGE, roi_start, PANEL_HEIGHT)

    # - 3rd and 4th: iBlue=(88/255,85/255,120/255), 0.05, sorted by start
    psl2_records = sorted(psl2_records, key=lambda record: record['start'])
    rows1 = plot_psl_panel(panel1, psl2_records, PANEL3_4_BLUE, roi_start, PANEL_HEIGHT, intron_only=True)
    # - For the bottom panel, the bars are iBlue without an outline.
    rows0 = plot_coverage_panel(panel0, psl2_records, PANEL3_4_BLUE, roi_start, roi_end)

    # These limits match the template layout. Do not scale all panels together;
    # each panel has a different row count and therefore needs different padding.
    panel3.set_ylim(0, rows3 + 1.8)
    panel2.set_ylim(0, rows2 + 40.6)
    panel1.set_ylim(0, rows1 + 7.2)
    panel0.set_ylim(-rows0, 0)

    for panel in panels:
        panel.set_xlim(0, roi_end - roi_start) # (0, 9000 = 45241000 - 45232000) 
        panel.set_xticks([]) # hide horizontal ticks
        panel.set_yticks([]) # hide vertical ticks

    return (psl1_records, psl2_records, gtf_records)

# Main function
def main():
    parser = runArgParser()
    args = parser.parse_args()
    outFile = args.outFile
    if outFile is None:
        outFile = parser.prog.split('.')[0] + '.png'

    # Create the four panels.
    panels = make_panels(figureWidth, figureHeight)

    # Render the panels.
    render_panels(args, panels)

    # - Save your final submission in 2400 dpi.
    plt.savefig(outFile, dpi=2400)

if __name__ == "__main__":
    main()