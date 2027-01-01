"""Regenerate the vector illustrations. Requires ReportLab."""
from pathlib import Path
from math import cos, sin, pi
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

HERE = Path(__file__).resolve().parent
ink, sea, rust = "#162E42", "#09645F", "#9A4829"
aqua, pale, wash = "#D2EAE6", "#F1F6F7", "#FAECE0"
grey, white, edge = "#536B78", "#FFFFFF", "#A9CAC6"

def page(name, h):
    global c
    c = Canvas(str(HERE / (name + ".pdf")), pagesize=(560, h), invariant=1)
    c.setTitle(name.replace("-", " ").title())
    c.setAuthor("Ningyi Li")
    c.setLineCap(1)
    c.setLineJoin(1)

def line(x, y, u, v, color=ink, width=1.6, dash=None):
    c.saveState()
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    if dash:
        c.setDash(dash)
    c.line(x, y, u, v)
    c.restoreState()

def rect(x, y, w, h, fill, outline=None, radius=0, width=1.2):
    c.saveState()
    c.setFillColor(HexColor(fill))
    c.setLineWidth(width)
    if outline:
        c.setStrokeColor(HexColor(outline))
    c.roundRect(x, y, w, h, radius, stroke=int(bool(outline)), fill=1)
    c.restoreState()

def oval(x, y, rx, ry=None, fill=None, stroke=ink, width=1.4, dash=None):
    ry = rx if ry is None else ry
    c.saveState()
    c.setLineWidth(width)
    if fill:
        c.setFillColor(HexColor(fill))
    if stroke:
        c.setStrokeColor(HexColor(stroke))
    if dash:
        c.setDash(dash)
    c.ellipse(x-rx, y-ry, x+rx, y+ry, stroke=int(bool(stroke)), fill=int(bool(fill)))
    c.restoreState()

def mark(x, y, color=ink, r=3.5):
    oval(x, y, r, fill=color, stroke=None)

def label(x, y, txt, size=12, color=ink, font="Helvetica", align="center"):
    c.setFillColor(HexColor(color))
    c.setFont(font, size)
    {"center": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[align](x, y, txt)

def math(x, y, txt, color=ink, size=16):
    label(x, y, txt, size, color, "Times-Italic")

def smallhead(x, y, txt):
    label(x, y, txt, 12, sea, "Helvetica-Bold", "left")

def curve(pts, color=ink, width=1.7):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.bezier(*pts)

def arrow(x, y, u, v, color=ink, width=1.4):
    line(x, y, u, v, color, width)
    size = ((x-u)**2 + (y-v)**2)**.5
    a, b = (x-u)/size, (y-v)/size
    for s in (-1, 1):
        line(u, v, u+5.0*a+s*2.7*b, v+5.0*b-s*2.7*a, color, width)

def filling():
    page("filling", 184)
    smallhead(8, 166, "A    Spatial section")
    smallhead(290, 166, "B    Evaluation after filling")
    rect(8, 6, 250, 146, pale, edge, 12)
    oval(175, 80, 38, fill=white, stroke=grey)
    oval(153, 80, 78, 57, stroke=sea, width=2)
    mark(175, 80)
    mark(101, 80, rust)
    mark(43, 80, rust)
    math(175, 90, "y")
    math(101, 90, "x*", rust)
    math(43, 90, "x", rust)
    label(175, 58, "hole", 11, grey)
    label(86, 21, "projector loop", 11, sea)
    line(88, 34, 96, 41, sea, 1)
    line(274, 5, 274, 153, edge, .8)
    arrow(302, 26, 302, 135, grey, 1.1)
    label(302, 10, "time", 11, grey)
    line(340, 23, 340, 132, ink, 2)
    line(509, 23, 509, 132, ink, 2)
    line(396, 44, 396, 111, rust, 2)
    line(450, 44, 450, 111, rust, 2)
    curve((396, 44, 396, 10, 450, 10, 450, 44), rust, 2)
    curve((396, 111, 396, 145, 450, 145, 450, 111), rust, 2)
    rect(326, 64, 84, 27, aqua, sea, 3)
    rect(437, 64, 85, 27, aqua, sea, 3)
    math(368, 72, "F", sea, 18)
    math(480, 72, "P", sea, 18)
    math(340, 6, "a")
    math(340, 138, "b")
    math(509, 6, "y")
    math(509, 138, "y")
    math(384, 44, "x", rust)
    math(465, 44, "x*", rust)
    c.save()

def crossings():
    page("crossings", 205)
    smallhead(8, 188, "A    One local crossing")
    smallhead(290, 188, "B    Two independent arcs")
    line(273, 4, 273, 176, edge, .8)
    oval(116, 90, 83, fill=pale, stroke=edge)
    oval(116, 90, 70, stroke=grey, dash=[3, 3], width=.85)
    oval(116, 90, 61, fill=aqua, stroke=sea)
    oval(116, 90, 48, stroke=sea, width=2.1)
    oval(116, 90, 35, fill=pale, stroke=sea)
    oval(116, 90, 27, stroke=grey, dash=[3, 3], width=.85)
    oval(116, 90, 14, fill=white, stroke=edge)
    line(136, 90, 193, 90, rust, 2.5)
    mark(136, 90, rust)
    mark(193, 90, rust)
    math(226, 98, "T", rust)
    line(216, 101, 193, 90, rust, .9)
    math(27, 140, "W", sea)
    line(38, 144, 82, 124, sea, .9)
    line(157, 145, 200, 156, grey, .85)
    label(205, 153, "collar", 11, grey, align="left")
    line(164, 56, 203, 40, sea, .85)
    label(207, 36, "support", 11, sea, align="left")
    rect(288, 10, 264, 156, pale, edge, 55)
    rect(311, 32, 218, 112, aqua, sea, 41)
    for x, y, d in ((369, 87, 1), (471, 87, -1)):
        oval(x, y, 34, fill=pale, stroke=sea)
        oval(x, y, 15, fill=white, stroke=edge)
        oval(x, y, 43, stroke=sea, width=1.1, dash=[3, 3])
        line(x, y+24*d, x, y+66*d, rust, 2.4)
        mark(x, y+24*d, rust)
        mark(x, y+66*d, rust)
    math(385, 148, "T", rust, 15)
    label(392, 145, "1", 9, rust)
    math(488, 18, "T", rust, 15)
    label(495, 15, "2", 9, rust)
    c.save()

def forest():
    page("forest", 187)
    smallhead(8, 170, "A    Regions in the plane")
    smallhead(325, 170, "B    Component forest")
    line(308, 4, 308, 158, edge, .8)
    rect(9, 6, 219, 148, aqua, sea, 34)
    rect(28, 24, 182, 112, white, sea, 24)
    oval(86, 80, 46, fill=wash, stroke=rust)
    oval(86, 80, 28, fill=white, stroke=rust)
    oval(86, 80, 15, fill=aqua, stroke=sea)
    oval(171, 80, 23, fill=wash, stroke=rust)
    oval(267, 80, 25, fill=aqua, stroke=sea)
    def badge(x, y, num, col=sea):
        label(x, y-4, str(num), 13, col, "Helvetica-Bold")
    badge(117, 145, 1)
    badge(86, 117, 2, rust)
    badge(171, 80, 3, rust)
    badge(86, 80, 4)
    badge(267, 80, 5)
    line(399, 138, 355, 81, grey, 1.4)
    line(399, 138, 443, 81, grey, 1.4)
    line(355, 81, 355, 24, grey, 1.4)
    for num,x,y in [(1,399,138), (2,355,81), (3,443,81), (4,355,24), (5,516,138)]:
        col = rust if num in [2,3] else sea
        oval(x, y, 14, fill=wash if col==rust else aqua, stroke=col)
        badge(x, y, num, col)
    label(484, 74, "roots", 11, grey, align="left")
    label(484, 57, "1 and 5", 12, ink, align="left")
    c.save()

def seam():
    page("seam", 174)
    smallhead(7, 157, "A    Collared decomposition")
    smallhead(348, 157, "B    Cycle basis")
    line(330, 3, 330, 146, edge, .8)
    # Opposite thickened combs overlap precisely in the three short strips.
    for i, y in enumerate((119, 65, 11)):
        rect(23, y, 157, 21, aqua)
        rect(144, y, 157, 21, wash)
        rect(144, y, 36, 21, "#B2CCC8")
    rect(9, 11, 33, 129, aqua, None, 4)
    rect(282, 11, 33, 129, wash, None, 4)
    for idx, y in enumerate((119, 65, 11), 1):
        for yy in (y, y+21):
            line(42, yy, 144, yy, sea, 1.15)
            line(144, yy, 180, yy, grey, 1.15)
            line(180, yy, 282, yy, rust, 1.15)
        line(144, y, 144, y+21, rust, 1, [2.4, 2])
        line(180, y, 180, y+21, sea, 1, [2.4, 2])
        label(162, y+6, str(idx), 12, ink, "Helvetica-Bold")
    for x, u, col in ((9,42,sea),(315,282,rust)):
        line(x, 11, x, 140, col, 1.15)
        line(x, 11, u, 11, col, 1.15)
        line(x, 140, u, 140, col, 1.15)
        line(u, 32, u, 65, col, 1.15)
        line(u, 86, u, 119, col, 1.15)
    label(26, 71, "L-", 12, sea, "Helvetica-Bold")
    label(298, 71, "L+", 12, rust, "Helvetica-Bold")
    for y in (45,99):
        label(162, y, "hole", 11, grey)
    curve((364,75,404,148,492,148,532,75), sea, 2.2)
    line(364,75,532,75, sea, 2.2)
    curve((364,75,404,2,492,2,532,75), rust, 2.2)
    mark(364,75, ink, 5)
    mark(532,75, ink, 5)
    label(447,135,"1", 11, sea, "Helvetica-Bold")
    label(447,81,"2", 11, sea, "Helvetica-Bold")
    label(447,5,"3   tree edge", 11, rust, "Helvetica-Bold")
    c.save()

def junctions():
    page("junctions", 144)
    line(150, 68, 410, 68, grey, 1.4, [4, 3])
    label(280, 76, "bridge", 12, grey)
    for x, side, color in [(150, -1, sea), (410, 1, rust)]:
        oval(x, 68, 25, fill=aqua if side < 0 else wash, stroke=None)
        for j, (dx, dy) in enumerate(((34, 52), (83, 0), (34, -52)), 1):
            u,v = x+side*dx, 68+side*dy
            arrow(u, v, x+side*dx*.1, 68+side*dy*.1, color, 1.6)
            mark(u, v, color)
            label(u+side*14, v-4, str(j), 12, color, "Helvetica-Bold")
        mark(x, 68, color, 4)
        label(x-41*side, 108, "+1" if side < 0 else "-1", 17, color, "Helvetica-Bold")
    c.save()

if __name__ == "__main__":
    filling()
    crossings()
    forest()
    seam()
    junctions()
