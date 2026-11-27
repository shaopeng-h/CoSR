"""Keep Figure 2's widened layout; redraw G text at its final aspect ratio.

Usage (Python 3 + Pillow + NumPy):
    python build_figure2_normal_text.py
    python build_figure2_normal_text.py --input Figure2_layout_base.png --output Figure2_corrected.png

Input is the assembled, widened Figure 2 from manuscript v3.31 (1487 x 2048).
No raw experimental data are needed. This is a typography-only raster repair:
data marks, axes, strip borders, panel positions, and all other panels remain
pixel-identical. Do not use the older, narrower 1505 x 2048 assembly as input.
"""
from pathlib import Path
import argparse
import json
import os
import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
SIZE = (1487, 2048)
SUPERSAMPLE = 4


def find_font(bold=False, font_dir=None):
    face = 'DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf'
    dirs = [font_dir, os.environ.get('FIGURE_FONT_DIR'),
            '/usr/share/fonts/truetype/dejavu',
            '/usr/local/share/fonts', str(HERE / 'fonts')]
    for directory in filter(None, dirs):
        candidate = Path(directory) / face
        if candidate.is_file():
            return str(candidate)
    # Pillow can also resolve installed font names on some systems.
    try:
        ImageFont.truetype(face, 16)
        return face
    except OSError as exc:
        raise RuntimeError('Install DejaVu Sans, or set --font-dir to its TTF folder.') from exc


def text_patch(text, size, font_path, rotation=0):
    """Rasterize at 4x; use equal x/y scale. Never resize text anisotropically."""
    font = ImageFont.truetype(font_path, round(size * SUPERSAMPLE))
    box = font.getbbox(text)
    pad = 3 * SUPERSAMPLE
    patch = Image.new('RGBA', (box[2]-box[0]+2*pad, box[3]-box[1]+2*pad))
    ImageDraw.Draw(patch).text((pad-box[0], pad-box[1]), text, font=font, fill='#111111')
    if rotation:
        # Orthogonal rotation preserves glyph shape.
        patch = patch.transpose(Image.Transpose.ROTATE_90)
    return patch.resize((round(patch.width/SUPERSAMPLE),
                         round(patch.height/SUPERSAMPLE)), Image.Resampling.LANCZOS)


def repair(input_path, output_path, font_dir=None):
    original = Image.open(input_path).convert('RGB')
    if original.size != SIZE:
        raise ValueError(f'Expected assembled v3.31 image {SIZE}; got {original.size}.')
    result = original.copy()
    draw = ImageDraw.Draw(result)
    permitted = np.zeros((SIZE[1], SIZE[0]), dtype=bool)
    regular = find_font(False, font_dir)
    bold = find_font(True, font_dir)

    def clear(box):
        x0,y0,x1,y1 = box
        draw.rectangle((x0,y0,x1-1,y1-1), fill='white')
        permitted[y0:y1,x0:x1] = True

    def put(text, center_x, center_y, size, is_bold=False, rotation=0, right=None):
        patch = text_patch(text, size, bold if is_bold else regular, rotation)
        x = round(center_x - patch.width/2) if right is None else round(right-patch.width)
        y = round(center_y - patch.height/2)
        result.paste(patch, (x,y), patch)
        permitted[y:y+patch.height,x:x+patch.width] = True

    # Replace only the strip interiors; retain the original border pixels.
    centers = [314, 774, 1225]
    labels = [
        ['Astrocyte/glial', 'Endothelial/vascular', 'GABAergic-interneuron'],
        ['Mitral/tufted-neuron', 'Olfactory sensory-input', 'Oligodendrocyte/myelin'],
    ]
    for row, y in enumerate([768,1122]):
        for col,(left,right) in enumerate([(113,515),(573,975),(1025,1426)]):
            clear((left,y-10,right,y+10))
            put(labels[row][col],centers[col],y,16,True)

    # Shared y title. Its old pixels overlap the left tick-label margin.
    clear((39,1005,79,1228))
    put('CoSR magnitude',59,1116,25,rotation=90)

    # Exact labels and anchor positions transcribed from the original plot;
    # these are display labels, not regenerated data or inferred statistics.
    tick_specs = [
        (0,0,['3','2','1','0'],[800,897,993,1091]),
        (0,1,['1.5','1.0','0.5','0.0'],[787,888,991,1093]),
        (0,2,['2.5','2.0','1.5','1.0','0.5','0.0'],[789,849,909,968,1029,1088]),
        (1,0,['1.5','1.0','0.5','0.0'],[1208,1286,1365,1443]),
        (1,1,['1.00','0.75','0.50','0.25','0.00'],[1150,1224,1298,1372,1446]),
        (1,2,['2.0','1.5','1.0','0.5','0.0'],[1186,1251,1315,1379,1443]),
    ]
    margins = [(80,104),(519,565),(979,1017)]
    for row,col,labels,ys in tick_specs:
        left,right = margins[col]
        for label,y in zip(labels,ys):
            # Include original antialiased edges, but never touch the axis ticks.
            # Left labels can extend to x=72; the y title is already repainted.
            x0 = 72 if col==0 and row==1 else left
            clear((x0,y-9,right,y+10))
            put(label,0,y,15,right=right-1)

    # Remove the old stretched category labels, then typeset at final size.
    clear((120,1455,1427,1487))
    for a,b in [(221,406),(683,866),(1134,1319)]:
        put('Boundary',a,1469,21)
        put('Core',b,1469,21)

    # G itself was in the stretched image; match the undistorted panel letters.
    clear((15,740,50,773))
    put('G',31,756,26,True)

    before=np.asarray(original);after=np.asarray(result)
    changed=np.any(before!=after,axis=2)
    assert not np.any(changed & ~permitted), 'Changes outside text regions.'
    # Preserve every data area exactly, including box edges, whiskers and fliers.
    data_boxes=[(112,782,517,1103),(572,782,977,1103),(1024,782,1428,1103),
                (112,1136,517,1453),(572,1136,977,1453),(1024,1136,1428,1453)]
    for x0,y0,x1,y1 in data_boxes:
        assert np.array_equal(before[y0:y1,x0:x1],after[y0:y1,x0:x1]), 'Data pixels changed.'
    assert np.array_equal(before[:740],after[:740]), 'A-F changed.'
    assert np.array_equal(before[1500:],after[1500:]), 'H-I changed.'
    output_path.parent.mkdir(parents=True,exist_ok=True)
    result.save(output_path,dpi=(300,300),optimize=True)
    report={'input_size':SIZE,'output_size':SIZE,'changed_pixels':int(changed.sum()),
            'data_areas_pixel_identical':True,'A_to_F_pixel_identical':True,
            'H_and_I_pixel_identical':True,'text_rendering':'4x supersampling, equal x/y scale',
            'source':'existing assembled figure; no model refit or source-data reconstruction'}
    output_path.with_suffix('.verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(output_path)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=HERE/'Figure2_layout_base.png')
    parser.add_argument('--output',type=Path,default=HERE/'Figure2_corrected.png')
    parser.add_argument('--font-dir',type=Path)
    args=parser.parse_args()
    repair(args.input,args.output,args.font_dir)
