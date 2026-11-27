"""Render Figure 1 and assemble Figures 2–6 at their manuscript placement widths."""
from pathlib import Path
import subprocess
import sys
import pymupdf as pdf
from matplotlib.font_manager import FontProperties, findfont
from PIL import Image
from fontTools.ttLib import TTFont
from style import PANEL_SIZE

HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parent / "figures/main"
# Bounds of the baked-in panel tags in the supplied v3.35 assets (source pixels).
# Their original image streams are embedded unchanged; PDF clipping excludes the tags.
TAGS = {
    2: [(17,22,35,40),(504,22,519,40),(990,22,1005,40),(18,406,35,424),(504,406,517,424),(991,406,1003,424),(22,746,40,766),(10,1521,26,1539),(764,1521,769,1539)],
    3: [(108,0,140,31),(112,430,137,461),(55,997,83,1030),(854,993,883,1024),(81,1507,103,1538)],
    4: [(65,47,95,76),(902,47,926,76),(67,541,91,571),(902,541,929,570),(68,1014,89,1043),(44,1421,64,1449)],
    5: [(46,39,76,68),(1114,38,1138,67),(120,937,145,967),(695,938,723,967),(1269,938,1289,967)],
    6: [(45,25,78,56),(1046,25,1072,56),(47,646,74,678),(1280,646,1309,677),(49,1177,71,1208),(680,1177,702,1208),(1307,1177,1337,1209)],
}
WIDTH = {2:412.920875, 3:431.391213, 4:471.228260, 5:481.881432, 6:481.895988}

def assemble(number):
    path = HERE / "inputs" / f"Figure{number}.png"
    with Image.open(path) as im:
        w, h = im.size
    scale = WIDTH[number] / w
    with pdf.open() as doc:
        page = doc.new_page(width=w*scale, height=h*scale)
        page.insert_image(page.rect, filename=str(path))
        stream = page.get_contents()[0]
        clip = [f"0 0 {w*scale} {h*scale} re"]
        for x,y,right,bottom in TAGS[number]:
            left, top = max(0,x-2), max(0,y-2)
            clip.append(f"{left*scale} {(h-bottom-2)*scale} {(right+2-left)*scale} {(bottom+2-top)*scale} re")
        command = ("q\n"+"\n".join(clip)+"\nW* n\n").encode()
        doc.update_stream(stream, command + doc.xref_stream(stream) + b"\nQ")
        font = findfont(FontProperties(family="DejaVu Sans",weight="bold"))
        with TTFont(font) as face:
            cmap = face.getBestCmap()
            units = face["head"].unitsPerEm
            bounds = {ch: (face["glyf"][cmap[ord(ch)]].xMin * PANEL_SIZE / units,
                           face["glyf"][cmap[ord(ch)]].xMax * PANEL_SIZE / units)
                      for ch in "ABCDEFGHI"}
        # Subtract each glyph's left bearing to align the visible ink.
        def left_bearing(letter):
            return bounds[letter][0]

        for index,(x,y,right,_) in enumerate(TAGS[number]):
            xpos = x*scale
            if number == 2 and index in (0,3,6,7):
                xpos = max(.5, right*scale-9.5)
            letter = chr(65+index)
            if number == 3 and letter in "ABCE":
                xpos = 55*scale + left_bearing("C") - left_bearing(letter)
            if number == 4 and letter == "F":
                xpos = 68*scale + left_bearing("E") - left_bearing("F")
            if number == 5 and letter in "CDE":
                # Left edges of TD031, TD021A and TD022 in source pixels.
                header_x = (191,765,1338)[index-2]*scale
                c_origin = 46*scale + left_bearing("A") - left_bearing("C")
                gap = 191*scale - c_origin - bounds["C"][1]
                xpos = header_x - gap - bounds[letter][1]
            page.insert_text((xpos,max(9.1,y*scale+8.85)),chr(65+index),
                             fontsize=PANEL_SIZE,fontfile=font,fontname="DVSbold",
                             color=(25/255,45/255,56/255))
        doc.subset_fonts()
        doc.save(OUTPUT / f"Figure{number}.pdf",deflate=True)

if __name__ == "__main__":
    OUTPUT.mkdir(parents=True,exist_ok=True)
    subprocess.run([sys.executable,str(HERE / "draw_figure1_v18.py")],check=True)
    for number in TAGS:
        assemble(number)
