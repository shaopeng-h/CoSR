from pathlib import Path
import csv

import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


ROOT = Path(__file__).resolve().parents[1]
SOURCE_DATA = ROOT / "source_data" / "mob"
UPLOAD = SOURCE_DATA / "figure2_panels"
OUT_DIR = ROOT / "outputs" / "figure2_historical"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT = OUT_DIR / "Figure2_10.7_terminology_updated.png"

FILES = {
    "A": "Figure2_A_HE_smoothed_module_score_Oligodendrocyte_myelin.png",
    "B": "Figure2_B_HE_Oligodendrocyte_myelin_expression_domain_edge_regions.png",
    "C": "Figure2_C_HE_module_CoSR_magnitude_Oligodendrocyte_myelin_adapt_0p05.png",
    "D": "Figure2_D_HE_smoothed_module_score_Olfactory_sensory_input.png",
    "E": "Figure2_E_HE_Olfactory_sensory_input_expression_domain_edge_regions.png",
    "F": "Figure2_F_HE_module_CoSR_magnitude_Olfactory_sensory_input_adapt_0p05.png",
    "G": "Figure2_G_boxplot_per_module_edge_vs_domain_interior_CoSR_magnitude.png",
    "H": "Figure2_H_distance_to_per_module_domain_edge_CoSR_magnitude_curve.png",
    "I": "Figure2_I_barplot_edge_fraction_CoSR_high_vs_expression_high.png",
}

W, H = 3000, 4080
canvas = Image.new("RGB", (W, H), "white")
draw = ImageDraw.Draw(canvas)


def font(size, bold=False):
    face = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    return ImageFont.truetype(f"/usr/share/fonts/truetype/dejavu/{face}", round(size * 1.18))


def centered_text(text, cx, y, f, fill="#20252b"):
    box = draw.textbbox((0, 0), text, font=f)
    draw.text((cx - (box[2] - box[0]) / 2, y), text, font=f, fill=fill)


def panel_letter(letter, x, y):
    draw.text((x, y), letter, font=font(42, True), fill="#111111")


def contain(im, crop_box, target_size, bg="white"):
    crop = im.crop(crop_box).convert("RGB")
    tw, th = target_size
    scale = min(tw / crop.width, th / crop.height)
    crop = crop.resize((round(crop.width * scale), round(crop.height * scale)), Image.Resampling.LANCZOS)
    out = Image.new("RGB", (tw, th), bg)
    out.paste(crop, ((tw - crop.width) // 2, (th - crop.height) // 2))
    return out


def recolor_boundary_categories(im):
    """Merge the old inner/outer-edge hues into one orange Boundary display hue."""
    arr = np.asarray(im.convert("RGB")).copy()
    rgb = arr.astype(np.float32) / 255.0
    mx = rgb.max(axis=2)
    mn = rgb.min(axis=2)
    delta = mx - mn
    sat = np.zeros_like(mx)
    nz = mx > 0
    sat[nz] = delta[nz] / mx[nz]

    hue = np.zeros_like(mx)
    d = delta > 1e-6
    r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    mr = d & (mx == r)
    mg = d & (mx == g)
    mb = d & (mx == b)
    hue[mr] = ((g[mr] - b[mr]) / delta[mr]) % 6
    hue[mg] = (b[mg] - r[mg]) / delta[mg] + 2
    hue[mb] = (r[mb] - g[mb]) / delta[mb] + 4
    hue /= 6.0

    # ggplot's green inner-edge and purple outer-edge colors. Restrict the
    # replacement to saturated pixels so the H&E raster is left intact.
    green = (sat > 0.30) & (hue > 0.16) & (hue < 0.36)
    purple = (sat > 0.28) & (hue > 0.69) & (hue < 0.91)
    mask = green | purple

    # Preserve antialiasing/brightness while assigning one orange hue.
    target = np.array([230.0, 159.0, 0.0], dtype=np.float32)
    value = mx[mask]
    target_scale = value / (target.max() / 255.0)
    recolored = np.clip(target[None, :] * target_scale[:, None], 0, 255)
    arr[mask] = recolored.astype(np.uint8)
    return Image.fromarray(arr, mode="RGB")


def extract_vertical_gradient(im, box):
    """Read the actual raster legend and return a low-to-high horizontal gradient."""
    x0, y0, x1, y1 = box
    a = np.asarray(im.convert("RGB"))[y0:y1, x0:x1]
    # Median across the bar width suppresses the original white tick marks.
    line = np.median(a, axis=1).astype(np.uint8)
    return line[::-1]


def horizontal_bar(x, y, width, gradient, label, ticks):
    h = 16
    positions = np.linspace(0, len(gradient) - 1, width)
    idx = np.clip(np.rint(positions).astype(int), 0, len(gradient) - 1)
    strip = np.repeat(gradient[idx][None, :, :], h, axis=0)
    canvas.paste(Image.fromarray(strip, mode="RGB"), (x, y))
    draw.rectangle((x, y, x + width, y + h), outline="#7b8792", width=1)
    centered_text(label, x + width / 2, y - 51, font(34, True), "#263746")
    for frac, text in ticks:
        tx = x + frac * width
        draw.line((tx, y + h, tx, y + h + 5), fill="#52616f", width=1)
        box = draw.textbbox((0, 0), text, font=font(26))
        draw.text((tx - (box[2] - box[0]) / 2, y + h + 7), text, font=font(26), fill="#52616f")


def discrete_legend(x, y):
    items = [
        ("Core", "#F8766D"),
        ("Boundary", "#E69F00"),
        ("Outside", "#00BFC4"),
    ]
    centered_text("Region", x + 430, y - 51, font(34, True), "#263746")
    starts = [x + 85, x + 345, x + 630]
    for (label, color), sx in zip(items, starts):
        draw.ellipse((sx, y, sx + 19, y + 19), fill=color, outline="white", width=1)
        draw.text((sx + 28, y - 10), label, font=font(32), fill="#36434f")


def clean_g_panel(im):
    im = im.convert("RGB").copy()
    d = ImageDraw.Draw(im)
    # Enlarge existing raster tick glyphs without changing their values/positions.
    for xa, xb in [(80, 117), (649, 702), (1228, 1274)]:
        for ya, yb in [(101, 642), (701, 1225)]:
            tile = np.asarray(im)[ya:yb, xa:xb]
            occupied = np.any(tile.min(axis=2) < 150, axis=1)
            rows = np.flatnonzero(occupied)
            for group in np.split(rows, np.where(np.diff(rows) > 1)[0]+1):
                if not len(group):
                    continue
                y0, y1 = ya+int(group[0]), ya+int(group[-1])+1
                dark = np.asarray(im)[y0:y1, xa:xb].min(axis=2)<150
                cols = np.flatnonzero(dark.any(axis=0))
                x0, x1 = xa+int(cols[0]), xa+int(cols[-1])+1
                glyph = im.crop((x0,y0,x1,y1))
                d.rectangle((x0,y0,x1-1,y1-1),fill="white")
                glyph = glyph.resize((round(glyph.width*1.16),round(glyph.height*1.16)),Image.Resampling.LANCZOS)
                im.paste(glyph,(x1-glyph.width,round((y0+y1-glyph.height)/2)))
    # The vertical axis title is raster text in the original G panel.
    area=(42,530,78,790)
    tile=im.crop(area)
    mask=np.asarray(tile).min(axis=2)<150
    yy,xx=np.where(mask)
    bounds=(area[0]+xx.min(),area[1]+yy.min(),area[0]+xx.max()+1,area[1]+yy.max()+1)
    glyph=im.crop(bounds)
    d.rectangle((bounds[0],bounds[1],bounds[2]-1,bounds[3]-1),fill="white")
    glyph=glyph.resize((round(glyph.width*1.7),round(glyph.height*1.7)),Image.Resampling.LANCZOS)
    im.paste(glyph,(round((bounds[0]+bounds[2]-glyph.width)/2),round((bounds[1]+bounds[3]-glyph.height)/2)))
    # Only the six facet-strip text interiors are replaced; borders/data stay intact.
    strips = [(130, 61, 638, 96), (715, 61, 1222, 96),
              (1286, 61, 1794, 96), (130, 656, 638, 691),
              (715, 656, 1222, 691), (1286, 656, 1794, 691)]
    for bounds, key in zip(strips, PROGRAM_ORDER):
        x0, y0, x1, y1 = bounds
        d.rectangle(bounds, fill="white")
        d.text(((x0+x1)/2, (y0+y1)/2), PROGRAM_LABELS[key],
               font=font(22, True), anchor="mm", fill="#111111")
    # Replace code-field labels with the display vocabulary fixed for Figure 2.
    d.rectangle((80, 1225, 1845, 1279), fill="white")
    centers = [(267, 455), (851, 1037), (1434, 1620)]
    for c1, c2 in centers:
        for text, cx in [("Boundary", c1), ("Core", c2)]:
            box = d.textbbox((0, 0), text, font=font(30))
            d.text((cx - (box[2] - box[0]) / 2, 1234), text, font=font(30), fill="#111111")
    return im


def clean_bottom_axis(im, label):
    im = im.convert("RGB").copy()
    d = ImageDraw.Draw(im)
    d.rectangle((0, 1223, im.width, im.height), fill="white")
    f = font(21)
    box = d.textbbox((0, 0), label, font=f)
    d.text(((im.width - (box[2] - box[0])) / 2, 1238), label, font=f, fill="#111111")
    return im


PROGRAM_LABELS = {
    "Astrocyte_glia": "Astrocyte/glial",
    "Endothelial_vascular": "Endothelial/vascular",
    "GABAergic_interneuron": "GABAergic-interneuron",
    "Mitral_tufted_neuron": "Mitral/tufted-neuron",
    "Olfactory_sensory_input": "Olfactory sensory-input",
    "Oligodendrocyte_myelin": "Oligodendrocyte/myelin",
}

PROGRAM_ORDER = list(PROGRAM_LABELS)
PROGRAM_WRAPPED = {
    "Astrocyte_glia": "Astrocyte/glial",
    "Endothelial_vascular": "Endothelial/\nvascular",
    "GABAergic_interneuron": "GABAergic-\ninterneuron",
    "Mitral_tufted_neuron": "Mitral/tufted-\nneuron",
    "Olfactory_sensory_input": "Olfactory\nsensory-input",
    "Oligodendrocyte_myelin": "Oligodendrocyte/\nmyelin",
}
PROGRAM_COLORS = {
    "Astrocyte_glia": "#F8766D",
    "Endothelial_vascular": "#B79F00",
    "GABAergic_interneuron": "#00BA38",
    "Mitral_tufted_neuron": "#00BFC4",
    "Olfactory_sensory_input": "#619CFF",
    "Oligodendrocyte_myelin": "#F564E3",
}


def read_csv_rows(path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def render_h_panel():
    """Replot panel H from its source-data table using frozen terminology."""
    rows = read_csv_rows(SOURCE_DATA / "distance_to_per_module_domain_edge_CoSR_curve.csv")
    fig, ax = plt.subplots(figsize=(9.25, 6.4), dpi=200)
    for program in PROGRAM_ORDER:
        subset = sorted(
            (row for row in rows if row["module"] == program),
            key=lambda row: int(row["distance_bin"]),
        )
        x = [float(row["mean_distance_to_domain_edge"]) for row in subset]
        y = [float(row["mean_CoSR_magnitude"]) for row in subset]
        ax.plot(
            x,
            y,
            marker="o",
            markersize=5.3,
            linewidth=2.0,
            color=PROGRAM_COLORS[program],
            label=PROGRAM_WRAPPED[program],
        )

    ax.set_xlabel("Distance to Boundary", fontsize=25)
    ax.set_ylabel("Mean CoSR magnitude", fontsize=25, labelpad=5)
    ax.tick_params(axis="both", labelsize=14.5, width=1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.2)
    ax.spines["bottom"].set_linewidth(1.2)
    ax.legend(
        title="Program",
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        fontsize=17.5,
        title_fontsize=21,
        handlelength=0.8,
        handletextpad=0.4,
        labelspacing=0.8,
    )
    fig.subplots_adjust(left=0.12, right=0.68, bottom=0.16, top=0.98)
    fig.canvas.draw()
    return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())


def render_i_panel():
    """Replot panel I from its source-data table using frozen terminology."""
    rows = read_csv_rows(
        SOURCE_DATA / "CoSR_high_vs_expression_high_per_module_edge_enrichment.csv"
    )
    by_program = {row["module"]: row for row in rows}

    # Preserve the original top-to-bottom ordering.
    top_to_bottom = [
        "Oligodendrocyte_myelin",
        "Olfactory_sensory_input",
        "Mitral_tufted_neuron",
        "GABAergic_interneuron",
        "Endothelial_vascular",
        "Astrocyte_glia",
    ]
    plotting_order = list(reversed(top_to_bottom))
    y = np.arange(len(plotting_order), dtype=float)
    cosr = [float(by_program[p]["edge_fraction_CoSR_high"]) for p in plotting_order]
    expr = [float(by_program[p]["edge_fraction_expression_high"]) for p in plotting_order]

    fig, ax = plt.subplots(figsize=(9.25, 6.4), dpi=200)
    bar_h = 0.34
    ax.barh(y - bar_h / 2, cosr, height=bar_h, color="#F8766D", label="CoSR-high spots")
    ax.barh(y + bar_h / 2, expr, height=bar_h, color="#00BFC4", label="Expression-high spots")
    ax.set_yticks(y)
    ax.set_yticklabels([PROGRAM_WRAPPED[p] for p in plotting_order], fontsize=18)
    ax.set_xlabel("Fraction within Boundary", fontsize=25)
    ax.tick_params(axis="x", labelsize=14.5, width=1.2)
    ax.tick_params(axis="y", length=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.2)
    ax.spines["bottom"].set_linewidth(1.2)
    ax.set_xlim(0, 0.55)
    # Compact vertical legend: vertical color keys and rotated labels use the
    # right margin without narrowing the bar-chart area.
    handles, labels = ax.get_legend_handles_labels()
    for handle in handles:
        handle.set_label("_nolegend_")
    legend_specs = [
        (0.845, "#F8766D", "CoSR-high spots"),
        (0.925, "#00BFC4", "Expression-high spots"),
    ]
    for x, color, label in legend_specs:
        fig.add_artist(
            Rectangle(
                (x - 0.012, 0.77),
                0.024,
                0.10,
                transform=fig.transFigure,
                facecolor=color,
                edgecolor="none",
            )
        )
        fig.text(
            x,
            0.51,
            label,
            rotation=90,
            ha="center",
            va="center",
            fontsize=13.5,
            color="#111111",
        )
    fig.subplots_adjust(left=0.30, right=0.80, bottom=0.16, top=0.98)
    fig.canvas.draw()
    return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())


src = {k: Image.open(UPLOAD / v).convert("RGB") for k, v in FILES.items()}
src["B"] = recolor_boundary_categories(src["B"])
src["E"] = recolor_boundary_categories(src["E"])
src["H"] = render_h_panel()
src["I"] = render_i_panel()

# Figure 1C-style crop: preserve the complete mOB spot field, exclude the
# scanner frame, title area and vertical legends, and fit it into one common canvas.
mob_crop = (390, 230, 1320, 1230)
boundary_crop = (250, 230, 1180, 1230)
col_x = [70, 1050, 2030]
panel_w, panel_h = 900, 610
row1_y, row2_y = 55, 830
for letter, x in zip("ABC", col_x):
    panel_letter(letter, x - 38, row1_y - 22)
    crop_box = boundary_crop if letter == "B" else mob_crop
    canvas.paste(contain(src[letter], crop_box, (panel_w, panel_h)), (x, row1_y))
for letter, x in zip("DEF", col_x):
    panel_letter(letter, x - 38, row2_y - 22)
    crop_box = boundary_crop if letter == "E" else mob_crop
    canvas.paste(contain(src[letter], crop_box, (panel_w, panel_h)), (x, row2_y))

# One compact legend band shared by the two triplets. Each continuous map keeps
# its own numeric scale because the two programs were plotted with different ranges.
grad_A = extract_vertical_gradient(src["A"], (1658, 548, 1724, 893))
grad_C = extract_vertical_gradient(src["C"], (1700, 538, 1765, 868))

horizontal_bar(185, 728, 650, grad_A, "Smoothed program score", [(0.00, "Low"), (1.00, "High")])
discrete_legend(1050, 721)
horizontal_bar(2155, 728, 650, grad_C, "CoSR magnitude", [(0.00, "Low"), (1.00, "High")])

# G--I: remove raster titles, use the freed width for larger panels, and retain
# axes/legends required to interpret the quantitative results. G is placed
# full-width because its six facets become unreadable in a one-third-width tile.
src["G"] = clean_g_panel(src["G"])

bottom_boxes = {
    "G": (450, 1515, 2550, 2940),
    "H": (45, 3020, 1475, 4025),
    "I": (1525, 3020, 2955, 4025),
}
bottom_crops = {
    "G": (35, 52, 1845, 1280),
    "H": (0, 0, 1850, 1280),
    "I": (0, 0, 1850, 1280),
}
for letter in "GHI":
    x0, y0, x1, y1 = bottom_boxes[letter]
    panel = contain(src[letter], bottom_crops[letter], (x1 - x0, y1 - y0))
    canvas.paste(panel, (x0, y0))
    panel_letter(letter, x0 - 28, y0 - 24)

canvas.save(OUT, dpi=(300, 300), optimize=True)
print(OUT)
