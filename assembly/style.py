"""Typography at the final 170 mm manuscript width."""
from matplotlib import font_manager, rcParams

PANEL_SIZE = 11
PAGE_WIDTH = 481.89

def configure_type():
    # Refresh the font list when Arial was installed after matplotlib's first run.
    for path in font_manager.findSystemFonts():
        if "arial" in path.lower():
            font_manager.fontManager.addfont(path)
    font_manager.findfont("Arial", fallback_to_default=False)
    rcParams.update({"font.family":"Arial", "font.size":8.5, "axes.labelsize":8.5,
                     "axes.titlesize":9, "xtick.labelsize":8, "ytick.labelsize":8,
                     "legend.fontsize":8, "pdf.fonttype":42, "axes.spines.top":False,
                     "axes.spines.right":False, "axes.linewidth":0.6, "mathtext.fontset":"custom",
                     "mathtext.rm":"Arial", "mathtext.it":"Arial:italic",
                     "mathtext.bf":"Arial:bold", "text.color":"#192d38"})
