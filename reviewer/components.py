"""Export the Fig. 3 and ED5 components separately from the two legacy 210 × 297 mm overlays."""
from pathlib import Path
import pikepdf

# Millimetres from the upper left of each original page.
BOXES = {
    'figure3_catalogue_and_markers.pdf':{
        'ED5c_catalogue':(0,53,119,120),
        'Fig3c_heatmap':(119,53,210,120),
        'Fig3e_BSG':(0,120,210,200),
        'Fig3f_cassette_exons':(0,200,72,275)},
    'figure3_v3_additions_overlay.pdf':{
        'Fig3c_CLTA_CD47':(167,52,210,115),
        'Fig3f_DYNC1I2_CHCHD3':(165,115,210,183),
        'Fig3d_gene_classes':(139,187,210,245)}
}

if __name__=='__main__':
    scale = 72/25.4
    for name,components in BOXES.items():
        with pikepdf.Pdf.open(name) as pdf:
            page = pdf.pages[0]
            assert abs(float(page.mediabox[3])-297*scale)<.01
            for label,(left,top,right,bottom) in components.items():
                page.cropbox = [x*scale for x in (left,297-bottom,right,297-top)]
                pdf.save(Path(label+'.pdf'))
