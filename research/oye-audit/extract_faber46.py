"""Extract published lift paths from four Faber thesis angle panels."""

import csv
import sys
from pathlib import Path

import numpy as np
import pdfplumber


def main(pdf):
    output = Path(__file__).with_name("inputs")
    with pdfplumber.open(pdf) as document:
        for name, pdf_page, top, left, first_x, step_x, nx, bottom, step_y, first_y, ny in (
            ("43", 41, 234.997, 118.118, 4, 2, 7, 354.240, 0.2, 0.4, 6),
            ("411", 52, 281.674, 89.227, 5, 5, 4, 405.479, 0.2, 0.8, 5),
            ("414", 56, 361.426, 89.227, 5, 5, 3, 486.516, 0.2, 0, 8),
        ):
            page = document.pages[pdf_page - 1]
            xgrid = sorted({l["x0"] for l in page.lines
                            if abs(l["top"]-top)<0.01 and left+1<l["x0"]<left+172
                            and l["height"]>120 and l["width"]<1e-6})
            ygrid = sorted({l["top"] for l in page.lines
                            if abs(l["x0"]-left)<0.01 and top+3<l["top"]<bottom+0.01
                            and l["width"]>160 and l["height"]<1e-6}, reverse=True)
            assert len(xgrid)==nx and len(ygrid)==ny, (name,xgrid,ygrid)
            xvalues, yvalues=first_x+step_x*np.arange(nx),first_y+step_y*np.arange(ny)
            x,y=np.polyfit(xgrid,xvalues,1),np.polyfit(ygrid,yvalues,1)
            for axis, grid, values in ((x,xgrid,xvalues),(y,ygrid,yvalues)):
                assert np.max(abs(np.polyval(axis,grid)-values)) < 1e-4
            for label, dash, color, length in (
                ("experiment", ([8,3,2,3],0),0.0,300 if name=="411" else 299),
                ("oye", ([],0),(0.0,0.4471,0.7412),302),
            ):
                curve, = [c for c in page.curves if left < c["x0"] < left+5
                          and top < c["top"] < bottom and c.get("dash")==dash
                          and c["stroking_color"]==color and len(c["pts"])==length]
                px, py = np.array(curve["pts"]).T
                write(output / f"faber{name}_{label}.csv", x, y, px, py)
        page = document.pages[45]
        vertical = sorted({
            l["x0"] for l in page.lines
            if 91 < l["x0"] < 221 and 124 < l["top"] < 126
            and l["height"] > 120 and l["width"] < 1e-6
        })
        horizontal = sorted({
            l["top"] for l in page.lines
            if 89 < l["x0"] < 90 and 130 < l["top"] < 246
            and l["width"] > 160 and l["height"] < 1e-6
        })
        assert len(vertical) == len(horizontal) == 4
        x = np.polyfit(vertical, [0, 5, 10, 15], 1)
        y = np.polyfit(horizontal, [1.5, 1, 0.5, 0], 1)
        assert np.max(abs(np.polyval(x, vertical) - [0, 5, 10, 15])) < 1e-4
        assert np.max(abs(np.polyval(y, horizontal) - [1.5, 1, 0.5, 0])) < 1e-4
        traces = {
            "faber46_steady.csv": lambda c: c["dash"] == ([10, 6], 0) and len(c["pts"]) == 17,
            "faber46_experiment.csv": lambda c: c["dash"] == ([8, 3, 2, 3], 0) and len(c["pts"]) == 299,
            "faber46_oye.csv": lambda c: c["stroking_color"] == (0.0, 0.4471, 0.7412) and len(c["pts"]) == 302,
        }
        for name, condition in traces.items():
            curve, = [c for c in page.curves if 89 < c["x0"] < 95 and c["top"] < 250 and condition(c)]
            px, py = np.array(curve["pts"]).T
            write(output / name, x, y, px, py)


def write(path, x, y, px, py):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("angle_deg", "cl"))
        writer.writerows(zip(np.polyval(x, px), np.polyval(y, py)))


if __name__ == "__main__":
    main(sys.argv[1])
