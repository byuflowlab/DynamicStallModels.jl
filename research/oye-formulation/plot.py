"""Render comparison figures from compare.jl outputs using Python's standard library."""

import csv
import math
from html import escape
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
PALETTE = ["#174a7e", "#ce6b22", "#14816b", "#a02b5a", "#6256a5", "#5d6471", "#97851a"]


def groups(file_name, key, x, y, order):
    result = defaultdict(list)
    with (RESULTS / file_name).open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            result[key(row)].append((float(row[x]), float(row[y])))
    return [(name, result[name]) for name in order]


def line_chart(file_name, title, x_label, y_label, curves):
    points = [(x, y) for _, curve in curves for x, y in curve
              if math.isfinite(x) and math.isfinite(y)]
    low_x, high_x = min(p[0] for p in points), max(p[0] for p in points)
    low_y, high_y = min(p[1] for p in points), max(p[1] for p in points)
    pad = (high_y - low_y) * 0.06 or 0.1
    low_y, high_y = low_y - pad, high_y + pad

    def x_position(x):
        return 90 + 565 * (x - low_x) / (high_x - low_x)

    def y_position(y):
        return 395 - 310 * (y - low_y) / (high_y - low_y)

    def label(x, y, value, **kwargs):
        properties = " ".join(f'{k.replace("_", "-")}="{v}"' for k, v in kwargs.items())
        return f'<text x="{x}" y="{y}" {properties}>{escape(str(value))}</text>'

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 910 470" role="img">',
        f'<title>{escape(title)}</title>',
        '<rect width="910" height="470" fill="#fbfcfe"/>',
        '<g font-family="Arial,sans-serif" fill="#162435" font-size="14">',
        label(90, 44, title, font_size=25, font_weight="bold"),
        label(370, 453, x_label, text_anchor="middle"),
        label(26, 245, y_label, text_anchor="middle", transform="rotate(-90 26 245)"),
    ]
    for i in range(6):
        x = low_x + (high_x - low_x) * i / 5
        y = low_y + (high_y - low_y) * i / 5
        px, py = x_position(x), y_position(y)
        svg.extend([
            f'<path d="M{px:.2f} 85V395 M90 {py:.2f}H655" stroke="#d9e3ed"/>',
            label(f"{px:.2f}", 417, f"{x:.3g}", text_anchor="middle"),
            label(79, f"{py+4:.2f}", f"{y:.3g}", text_anchor="end"),
        ])
    for i, (name, curve) in enumerate(curves):
        color = PALETTE[i % len(PALETTE)]
        commands = []
        connect = False
        for x, y in curve:
            if not (math.isfinite(x) and math.isfinite(y)):
                connect = False
                continue
            command = "L" if connect else "M"
            commands.append(f"{command}{x_position(x):.1f} {y_position(y):.1f}")
            connect = True
        stroke = f'stroke="{color}" stroke-width="2"'
        if i > 2:
            stroke += ' stroke-dasharray="6 4"'
        svg.append(f'<path d="{" ".join(commands)}" fill="none" {stroke}/>')
        legend_y = 105 + i * 31
        svg.append(f'<path d="M680 {legend_y}h19" {stroke}/>')
        svg.append(label(705, legend_y + 4, name, font_size=13))
    svg.append('</g></svg>')
    FIGURES.mkdir(exist_ok=True)
    (FIGURES / file_name).write_text("\n".join(svg) + "\n", encoding="utf-8")


def model(row):
    return row["model"]


def main():
    methods = ["Hansen", "Faber", "Quadratic"]
    for index, title, variable, unit, names in [
        (1, "Static lift polars", "static_lift", "Lift coefficient", ["Faber", "FaberTrace"]),
        (2, "Attached-flow reference line", "attached_lift", "Lift coefficient", ["Hansen"]),
        (3, "Static attachment fraction", "f_static", "Attachment fraction", methods + ["HansenEarlyCutoff", "BYUBaseline"]),
        (4, "Fully separated lift", "separated_lift", "Lift coefficient", methods + ["HansenEarlyCutoff"]),
        (8, "Difference in static attachment from Hansen", "f_difference_from_hansen", "Difference in attachment", ["Faber", "Quadratic", "HansenEarlyCutoff", "BYUBaseline"]),
    ]:
        curves = groups("static.csv", model, "angle_deg", variable, names)
        line_chart(f"{index:02d}_{variable}.svg", title, "Angle of attack (deg)", unit, curves)
    for index, title, x, y, x_label, y_label in [
        (5, "Lagged attachment in Figure 4.3 motion", "time_s", "f_dynamic", "Time in cycle (s)", "Attachment fraction"),
        (6, "Dynamic lift in Figure 4.3 motion", "time_s", "lift", "Time in cycle (s)", "Lift coefficient"),
        (7, "Figure 4.3 lift hysteresis", "angle_deg", "lift", "Angle of attack (deg)", "Lift coefficient"),
    ]:
        curves = groups("cycles.csv", model, x, y, methods + ["FaberTrace", "HansenEarlyCutoff"])
        if index == 7:
            with (ROOT / "inputs" / "Faber2018_Fig4_3a_experimental_CL.csv").open(newline="") as stream:
                data = [(float(row["alpha_deg"]), float(row["CL"])) for row in csv.DictReader(stream)]
            curves.append(("Digitized experiment", data))
            references = []
            for side in ("up", "down"):
                with (ROOT / "inputs" / f"faber_oye_{side}.csv").open(newline="") as stream:
                    references.extend((float(a), float(cl)) for a, cl in csv.reader(stream))
            curves.append(("Digitized thesis Øye", references))
        line_chart(f"{index:02d}_{x}_{y}.svg", title, x_label, y_label, curves)

    rows = defaultdict(list)
    with (RESULTS / "boundaries.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["model"] in ["Hansen", "Faber", "BYUBaseline"] and float(row["offset_rad"]) != 0:
                rows[row["model"]].append((float(row["center_deg"]), float(row["offset_rad"]), float(row["f_static"])))
    centers = sorted(set(point[0] for point in rows["Hansen"]))
    for center in (min(centers, key=abs), 13.75):
        curves = [(name, sorted((dx * 1e6, y) for x, dx, y in points if abs(x-center) < 1e-6))
                  for name, points in rows.items()]
        suffix = "root" if abs(center) < 1 else "cutoff"
        line_chart(f"09_{suffix}.svg", f"Attachment near {center:.3f}°",
                   "Offset angle (µrad)", "Static attachment fraction", curves)

    with (RESULTS / "convergence.csv").open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["model"] == "Faber"]
    curves = [(method, [(math.log10(float(row["steps"])), math.log10(float(row["lift_rmse"])))
                        for row in rows if row["integrator"] == method])
              for method in ("midpoint", "endpoint", "euler")]
    line_chart("10_convergence.svg", "Time-step convergence for the Faber closure",
               "log₁₀ steps per cycle", "log₁₀ lift RMSE", curves)


if __name__ == "__main__":
    main()
