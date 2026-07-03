"""Dependency-free SVG previews of the locked Matplotlib figure specification.

These previews support visual QA when Matplotlib cannot be installed. They are
deliberately named FALLBACK_PREVIEW and must not be represented as Matplotlib
outputs. The publication command remains ``python -m inrg figures``.
"""

from __future__ import annotations

import csv
import math
import shutil
from html import escape
from pathlib import Path

from .figure_data import CHARCOAL, COPPER, LIGHT_GRAY, MID_GRAY, NAVY, WHITE
from .io import write_json


WIDTH, HEIGHT = 1440, 760
PANEL_W, PANEL_H = 670, 690


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


class SVG:
    """Small deterministic SVG writer used only for dependency-free QA previews."""
    def __init__(self):
        self.items = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="7.2in" height="3.8in" '
            f'viewBox="0 0 {WIDTH} {HEIGHT}" role="img">',
            f'<rect width="{WIDTH}" height="{HEIGHT}" fill="{WHITE}"/>',
        ]

    def line(self, x1, y1, x2, y2, *, color=MID_GRAY, width=2, dash=""):
        dashed = f' stroke-dasharray="{dash}"' if dash else ""
        self.items.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{color}" stroke-width="{width}"{dashed}/>'
        )

    def rect(self, x, y, w, h, *, fill=WHITE, stroke="none", width=1, radius=0, hatch=False):
        self.items.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
            f'rx="{radius}" fill="{fill}" stroke="{stroke}" stroke-width="{width}"/>'
        )
        if hatch:
            step = 12
            current = x - h
            while current < x + w:
                x1 = max(x, current)
                y1 = y + h - max(0, x - current)
                x2 = min(x + w, current + h)
                y2 = y + h - min(h, x + w - current)
                if x2 >= x1 and y2 <= y + h:
                    self.line(x1, y1, x2, y2, color=CHARCOAL, width=0.8)
                current += step

    def circle(self, x, y, radius=5, *, fill=WHITE, stroke=NAVY, width=2):
        self.items.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{width}"/>'
        )

    def text(self, x, y, value, *, size=16, color=CHARCOAL, weight="normal", anchor="start"):
        lines = str(value).split("\n")
        self.items.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="DejaVu Sans,Arial,sans-serif" '
            f'font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{anchor}">'
        )
        for index, line in enumerate(lines):
            dy = 0 if index == 0 else size * 1.18
            self.items.append(f'<tspan x="{x:.2f}" dy="{dy:.2f}">{escape(line)}</tspan>')
        self.items.append("</text>")

    def rotated_text(self, x, y, value, *, size=16, color=CHARCOAL, weight="normal", angle=-90):
        self.items.append(
            f'<text x="{x:.2f}" y="{y:.2f}" transform="rotate({angle} {x:.2f} {y:.2f})" '
            f'font-family="DejaVu Sans,Arial,sans-serif" font-size="{size}" '
            f'font-weight="{weight}" fill="{color}" text-anchor="middle">{escape(str(value))}</text>'
        )

    def polyline(self, points, *, color=NAVY, width=2, dash="", fill="none"):
        coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        dashed = f' stroke-dasharray="{dash}"' if dash else ""
        self.items.append(
            f'<polyline points="{coords}" fill="{fill}" stroke="{color}" '
            f'stroke-width="{width}"{dashed}/>'
        )

    def save(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(self.items + ["</svg>"]) + "\n", encoding="utf-8")


def _panel(svg: SVG, x: float, letter: str, title: str, subtitle: str, *, simulation=True):
    svg.text(x, 34, f"{letter}   {title}", size=20, color=NAVY, weight="bold")
    svg.text(x, 59, subtitle, size=16, color=MID_GRAY)


def _foreground_letter(svg: SVG, x: float, letter: str):
    """Redraw panel letters last so no later plot element can obscure them."""
    svg.rect(x - 5, 5, 34, 38, fill=WHITE)
    svg.text(x, 35, letter, size=25, weight="bold")


def _foreground_stamp(svg: SVG, panel_x: float):
    """Redraw the required simulation stamp after all plot elements."""
    svg.rect(panel_x + PANEL_W - 135, 70, 125, 30, fill=WHITE, stroke=COPPER, width=2, radius=6)
    svg.text(panel_x + PANEL_W - 72.5, 91, "SIMULATION", size=16, color=NAVY, weight="bold", anchor="middle")


def _axes(svg: SVG, x, y, w, h, xlabel="", ylabel=""):
    svg.line(x, y + h, x + w, y + h, color=CHARCOAL, width=2)
    svg.line(x, y, x, y + h, color=CHARCOAL, width=2)
    if xlabel:
        svg.text(x + w / 2, y + h + 45, xlabel, size=16, anchor="middle")
    if ylabel:
        svg.text(x - 5, y - 12, ylabel, size=16, color=CHARCOAL)


def _scale(value, low, high, start, length, *, reverse=False):
    ratio = 0.5 if high == low else (value - low) / (high - low)
    if reverse:
        ratio = 1.0 - ratio
    return start + ratio * length


def _heat_color(value, low, high):
    ratio = max(0.0, min(1.0, (value - low) / (high - low))) if high > low else 0.0
    anchors = ((255, 255, 255), (180, 106, 60), (23, 50, 77))
    if ratio <= 0.5:
        a, b, t = anchors[0], anchors[1], ratio * 2
    else:
        a, b, t = anchors[1], anchors[2], (ratio - 0.5) * 2
    rgb = tuple(round(a[i] + (b[i] - a[i]) * t) for i in range(3))
    return "#" + "".join(f"{channel:02X}" for channel in rgb)


def _colorbar(svg: SVG, x, y, h, low, high, label):
    steps = 36
    for index in range(steps):
        value = low + (high - low) * index / max(1, steps - 1)
        yy = y + h - (index + 1) * h / steps
        svg.rect(x, yy, 14, h / steps + 0.5, fill=_heat_color(value, low, high))
    svg.rect(x, y, 14, h, fill="none", stroke=CHARCOAL, width=1)
    svg.text(x + 19, y + 6, f"{high:.2g}", size=16)
    svg.text(x + 19, y + h, f"{low:.2g}", size=16)
    svg.rotated_text(x + 51, y + h / 2, label, size=16)


def _figure1(table_dir: Path, output_dir: Path) -> Path:
    svg = SVG()
    _panel(
        svg,
        25,
        "A",
        "Decision pathway for informative non-detection",
        "Protocol pathway; harms explicit",
        simulation=False,
    )
    px, py, pw, ph = 40, 135, 630, 520
    nodes = {row["node_id"]: row for row in _rows(table_dir / "figure1A_decision_nodes.csv")}
    for edge in _rows(table_dir / "figure1A_decision_edges.csv"):
        a, b = nodes[edge["source"]], nodes[edge["target"]]
        x1 = px + float(a["x"]) * pw + 48
        y1 = py + (1 - float(a["y"])) * ph
        x2 = px + float(b["x"]) * pw - 48
        y2 = py + (1 - float(b["y"])) * ph
        svg.line(x1, y1, x2, y2, width=2)
    for row in nodes.values():
        x = px + float(row["x"]) * pw
        y = py + (1 - float(row["y"])) * ph
        kind = row["kind"]
        if kind == "harm":
            svg.text(x, y, row["label"], size=16, anchor="middle")
            continue
        fill = NAVY if kind == "certify" else ("#F2E7DF" if kind == "abstain" else WHITE)
        stroke = COPPER if kind == "abstain" else NAVY
        svg.rect(x - 64, y - 42, 128, 84, fill=fill, stroke=stroke, width=2, radius=12)
        text_size = 13 if "Plasma-" in str(row["label"]) else (14 if kind in {"entry", "decision"} else 16)
        line_count = len(str(row["label"]).split("\n"))
        text_y = y - (line_count - 1) * text_size * 1.18 / 2 + text_size * 0.25
        svg.text(
            x,
            text_y,
            row["label"],
            size=text_size,
            color=WHITE if kind == "certify" else CHARCOAL,
            weight="bold" if kind in {"certify", "abstain"} else "normal",
            anchor="middle",
        )

    _panel(svg, 735, "B", "Worked simultaneous certificate", "Synthetic 3-locus panel; illustrative 10% threshold")
    rows = _rows(table_dir / "figure1B_certificate.csv")
    x, y, w, h = 835, 165, 520, 430
    threshold = float(rows[0]["illustrative_locked_clone_fraction_threshold"])
    max_x = threshold * 1.25
    _axes(svg, x, y, w, h, "Upper clone-fraction bound")
    tx = _scale(threshold, 0, max_x, x, w)
    svg.line(tx, y, tx, y + h, color=COPPER, width=3, dash="10 7")
    svg.text(tx - 4, y - 10, "illustrative threshold", size=16, color=COPPER, anchor="end")
    for index, row in enumerate(rows):
        center = y + 85 + index * 120
        value = float(row["clone_fraction_upper_bound"])
        end = _scale(value, 0, max_x, x, w)
        svg.rect(x, center - 24, end - x, 48, fill=NAVY)
        svg.text(x - 12, center + 6, row["locus"], size=16, anchor="end")
        svg.text(end + 10, center + 6, f"{value:.3f}; n={row['effective_molecules']}", size=16)
    _foreground_stamp(svg, 735)
    path = output_dir / "FALLBACK_PREVIEW_figure_1_decision_certificate.svg"
    svg.save(path)
    return path


def _figure2(table_dir: Path, output_dir: Path) -> Path:
    svg = SVG()
    calibration = _rows(table_dir / "figure2A_calibration.csv")
    _panel(
        svg,
        25,
        "A",
        "Calibration to allocated locus alpha",
        f"20,000/point; seed {calibration[0]['seed']}; illustrative 20/80 split",
    )
    x, y, w, h = 115, 155, 520, 440
    _axes(svg, x, y, w, h, "Allocated per-locus alpha", "Empirical false-certification rate")
    max_v = max(float(row["allocated_per_locus_alpha"]) for row in calibration) * 1.12
    svg.line(x, y + h, x + w, y, color=COPPER, width=2, dash="9 6")
    for row in calibration:
        xv = float(row["allocated_per_locus_alpha"])
        value = float(row["empirical_false_certification_rate"])
        low, high = float(row["ci_lower"]), float(row["ci_upper"])
        sx = _scale(xv, 0, max_v, x, w)
        sy = _scale(value, 0, max_v, y, h, reverse=True)
        slo = _scale(low, 0, max_v, y, h, reverse=True)
        shi = _scale(high, 0, max_v, y, h, reverse=True)
        svg.line(sx, slo, sx, shi, color=NAVY, width=3)
        svg.circle(sx, sy, 7, fill=WHITE, stroke=NAVY, width=3)
        svg.text(sx + 10, sy - 10, f"FWER {100*float(row['nominal_total_family_wise_alpha']):g}%", size=16)

    comparison = _rows(table_dir / "figure2B_comparators.csv")
    _panel(
        svg,
        735,
        "B",
        "Safety and coverage together",
        (
            f"Paired states; seed {comparison[0]['seed']}; "
            f"n={comparison[0]['replicates_per_state']}/state"
        ),
    )
    x, y, w, h = 810, 155, 555, 440
    _axes(svg, x, y, w, h, "", "Proportion")
    group = w / len(comparison)
    for index, row in enumerate(comparison):
        center = x + group * (index + 0.5)
        risk = float(row["conditional_false_certification_risk_among_eligible"])
        coverage = float(row["decision_coverage_in_true_negative_state"])
        for offset, value, color, hatch in ((-24, risk, COPPER, True), (12, coverage, NAVY, False)):
            top = _scale(value, 0, 1, y, h, reverse=True)
            svg.rect(center + offset, top, 26, y + h - top, fill=color, stroke=CHARCOAL, hatch=hatch)
        label = {
            "INR-Gate locked": "INR-Gate\nlocked",
            "Naive negative=absent": "Naive\nnegative",
            "Fixed molecule depth": "Fixed\nmolecules",
            "Total read depth": "Total\nreads",
        }[row["method"]]
        svg.text(center, y + h + 28, label, size=16, anchor="middle")
    svg.rect(980, 112, 20, 15, fill=COPPER, hatch=True)
    svg.text(1008, 125, "conditional risk", size=16)
    svg.rect(1175, 112, 20, 15, fill=NAVY)
    svg.text(1203, 125, "coverage", size=16)
    _foreground_stamp(svg, 25)
    _foreground_stamp(svg, 735)
    path = output_dir / "FALLBACK_PREVIEW_figure_2_calibration_comparators.svg"
    svg.save(path)
    return path


def _heatmap(
    svg: SVG, rows, row_key, col_key, value_key, x, y, w, h, xlabel, ylabel,
    *, boundary=None, log_color=False, colorbar_label="",
):
    row_values = sorted({float(row[row_key]) for row in rows})
    col_values = sorted({float(row[col_key]) for row in rows})
    raw_values = [float(row[value_key]) for row in rows]
    values = [math.log10(value) for value in raw_values] if log_color else raw_values
    low, high = min(values), max(values)
    cw, ch = w / len(col_values), h / len(row_values)
    lookup = {(float(row[row_key]), float(row[col_key])): float(row[value_key]) for row in rows}
    for iy, rv in enumerate(row_values):
        for ix, cv in enumerate(col_values):
            value = lookup[(rv, cv)]
            color_value = math.log10(value) if log_color else value
            yy = y + h - (iy + 1) * ch
            svg.rect(x + ix * cw, yy, cw + 0.4, ch + 0.4, fill=_heat_color(color_value, low, high))
            if boundary is not None and value > boundary:
                svg.rect(x + ix * cw + 1, yy + 1, cw - 2, ch - 2, fill="none", stroke=CHARCOAL, width=1)
    _axes(svg, x, y, w, h, xlabel, ylabel)
    for ix, value in enumerate(col_values):
        svg.text(x + (ix + 0.5) * cw, y + h + 25, f"{value:g}", size=16, anchor="middle")
    for iy, value in enumerate(row_values):
        svg.text(x - 10, y + h - (iy + 0.5) * ch + 5, f"{value:g}", size=16, anchor="end")
    if colorbar_label:
        _colorbar(svg, x + w + 10, y, h, low, high, colorbar_label)


def _figure3(table_dir: Path, output_dir: Path) -> Path:
    svg = SVG()
    operating = _rows(table_dir / "figure3A_operating_region.csv")
    _panel(svg, 25, "A", "Operating-region molecule depth", "3 loci; molecules/locus; illustrative 20/80 alpha split")
    _heatmap(
        svg, operating, "tumor_fraction_lower_bound", "illustrative_clone_fraction_threshold",
        "minimum_effective_molecules", 105, 165, 480, 430,
        "Illustrative clone-fraction threshold", "Tumor-fraction lower bound",
        log_color=True, colorbar_label="Required molecules/locus (log10)",
    )

    failures = _rows(table_dir / "figure3B_failure_region.csv")
    _panel(
        svg,
        735,
        "B",
        "Dropout/dependence failure region",
        f"Boundary clone; n={failures[0]['effective_molecules_assumed']} effective molecules",
    )
    boundary = float(failures[0]["prespecified_boundary"])
    _heatmap(
        svg, failures, "umi_family_dependence_rho", "locus_dropout_probability",
        "false_certification_probability_if_ignored", 805, 165, 480, 430,
        "Unrecognized locus dropout", "UMI dependence (rho)", boundary=boundary,
        colorbar_label="False-certification probability",
    )
    svg.text(815, 135, "outlined cell: conditional risk > 5%", size=16, color=COPPER)
    _foreground_stamp(svg, 25)
    _foreground_stamp(svg, 735)
    path = output_dir / "FALLBACK_PREVIEW_figure_3_operating_failures.svg"
    svg.save(path)
    return path


def _figure4(table_dir: Path, output_dir: Path) -> Path:
    svg = SVG()
    sensitivity = _rows(table_dir / "figure4A_sensitivity.csv")
    _panel(
        svg,
        25,
        "A",
        "Assumption-sensitive required depth",
        "One-at-a-time stress tests; log10 effective-molecule depth",
    )
    x, y, w, h = 300, 150, 340, 455
    values = [
        float(row[key])
        for row in sensitivity
        for key in ("minimum_depth_interval_low", "minimum_depth_interval_high")
    ]
    low, high = math.log10(min(values)), math.log10(max(values))
    _axes(svg, x, y, w, h, "Minimum effective molecules/locus (log10)")
    step = h / len(sensitivity)
    for index, row in enumerate(sensitivity):
        center = y + (index + 0.5) * step
        lo = _scale(math.log10(float(row["minimum_depth_interval_low"])), low, high, x, w)
        hi = _scale(math.log10(float(row["minimum_depth_interval_high"])), low, high, x, w)
        point = _scale(math.log10(float(row["minimum_depth_at_reference"])), low, high, x, w)
        svg.line(lo, center, hi, center, color=COPPER, width=4)
        svg.circle(point, center, 7, fill=WHITE, stroke=NAVY, width=3)
        label = row["factor"].replace(
            "Relative resistant-compartment ",
            "Relative resistant-compartment\n",
        )
        svg.text(x - 15, center + 4, label, size=16, anchor="end")

    frontier = _rows(table_dir / "figure4B_risk_coverage.csv")
    _panel(
        svg,
        760,
        "B",
        "Hostile controls cross safety boundary",
        (
            "Boundary-positive/true-negative simulations; "
            f"n={frontier[0]['replicates_per_state']}/state"
        ),
    )
    x, y, w, h = 825, 245, 520, 320
    max_risk = max(float(row["conditional_false_certification_risk_among_eligible"]) for row in frontier) * 1.1
    _axes(svg, x, y, w, h, "Coverage in true-negative states", "Conditional false-certification risk")
    boundary = float(frontier[0]["safety_boundary"])
    sy = _scale(boundary, 0, max_risk, y, h, reverse=True)
    svg.line(x, sy, x + w, sy, color=CHARCOAL, width=2, dash="10 7")
    svg.text(x + 5, sy - 8, "5% safety boundary", size=16)
    methods = []
    for row in frontier:
        if row["method"] not in methods:
            methods.append(row["method"])
    dashes = ("", "12 7", "4 6", "14 6 4 6", "8 5", "3 5")
    legend_labels = {
        "INR-Gate locked": "INR-Gate locked",
        "Shuffled tumor fraction": "Shuffled tau_L",
        "Randomized coverage": "Randomized molecules",
        "Total read depth": "Total reads",
        "No tumor-fraction qualification": "No tumor-fraction qualification",
        "Misspecified dependence": "Dependence ignored",
    }
    for index, method in enumerate(methods):
        selected = sorted(
            (row for row in frontier if row["method"] == method),
            key=lambda row: float(row["family_wise_alpha_setting"]),
        )
        points = [
            (
                _scale(float(row["decision_coverage_in_true_negative_state"]), 0, 1, x, w),
                _scale(
                    float(row["conditional_false_certification_risk_among_eligible"]),
                    0,
                    max_risk,
                    y,
                    h,
                    reverse=True,
                ),
            )
            for row in selected
        ]
        color = NAVY if index % 2 == 0 else COPPER
        svg.polyline(points, color=color, width=3, dash=dashes[index])
        for px, py in points:
            svg.circle(px, py, 5, fill=color if index == 0 else WHITE, stroke=color, width=2)
        legend_y = 112 + (index // 2) * 27
        legend_x = 790 + (index % 2) * 320
        svg.line(legend_x, legend_y, legend_x + 24, legend_y, color=color, width=3, dash=dashes[index])
        svg.text(legend_x + 32, legend_y + 5, legend_labels[method], size=14)
    _foreground_stamp(svg, 25)
    _foreground_stamp(svg, 760)
    path = output_dir / "FALLBACK_PREVIEW_figure_4_sensitivity_controls.svg"
    svg.save(path)
    return path


def render_svg_previews(table_dir: str | Path, output_dir: str | Path) -> list[Path]:
    """Render provenance-labeled SVG previews from the locked source tables."""
    table_dir, output_dir = Path(table_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = [
        _figure1(table_dir, output_dir),
        _figure2(table_dir, output_dir),
        _figure3(table_dir, output_dir),
        _figure4(table_dir, output_dir),
    ]
    aliases: dict[str, str] = {}
    for source in paths:
        alias = output_dir / source.name.replace("FALLBACK_PREVIEW_", "")
        shutil.copyfile(source, alias)
        aliases[alias.name] = source.name
    (output_dir / "FALLBACK_PREVIEW_README.txt").write_text(
        "These SVGs are dependency-free QA previews generated from the same locked CSVs.\n"
        "They are not Matplotlib outputs and must not be represented as publication finals.\n"
        "Production-friendly filename aliases in this directory retain the same fallback renderer provenance.\n"
        "Use `python -m inrg figures ...` after installing the [figures] extra for Matplotlib PNG/PDF exports.\n",
        encoding="utf-8",
    )
    write_json(output_dir / "FALLBACK_PREVIEW_metadata.json", {
        "renderer": "dependency_free_svg_preview",
        "renderer_chain": {
            "svg": "pure-Python dependency-free SVG renderer",
            "png": "Sharp rasterization of the same SVG at 4320x2280",
            "pdf": "headless Chrome vector print of the same SVG in this restricted runtime",
        },
        "matplotlib_output": False,
        "synthetic_data": True,
        "patient_level_data_included": False,
        "source_metadata": str(table_dir / "figure_metadata.json"),
        "source_manifest": str(table_dir / "figure_manifest.csv"),
        "source_tables": {
            "figure_1": ["figure1A_decision_nodes.csv", "figure1A_decision_edges.csv", "figure1B_certificate.csv"],
            "figure_2": ["figure2A_calibration.csv", "figure2B_comparators.csv"],
            "figure_3": ["figure3A_operating_region.csv", "figure3B_failure_region.csv"],
            "figure_4": ["figure4A_sensitivity.csv", "figure4B_risk_coverage.csv"],
        },
        "outputs": [path.name for path in paths] + list(aliases),
        "production_friendly_outputs": [
            f"{Path(name).stem}.{extension}"
            for name in aliases for extension in ("svg", "png", "pdf")
        ],
        "production_friendly_aliases_to_provenance_files": aliases,
        "limitations": [
            "QA preview renderer, not Matplotlib; install the pinned Matplotlib extra for publication PNG/PDF renders",
            "fallback PDFs use a US-Letter page even though the embedded SVG composition is 7.2x3.8 inches",
        ],
    })
    return paths
