"""Publication figure rendering from locked source tables with Matplotlib."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

from .figure_data import NAVY, COPPER, CHARCOAL, MID_GRAY, LIGHT_GRAY


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _stamp(ax) -> None:
    ax.text(
        0.02, 0.97, "SIMULATION", transform=ax.transAxes, va="top", ha="left",
        fontsize=8, fontweight="bold", color=NAVY,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": COPPER, "linewidth": 0.9},
        zorder=20,
    )


def _panel(ax, letter: str, title: str, subtitle: str, simulation: bool = True) -> None:
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", color=NAVY, pad=20)
    ax.text(0.0, 1.02, subtitle, transform=ax.transAxes, fontsize=8, color=MID_GRAY, va="bottom")
    ax.text(-0.08, 1.12, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", color=CHARCOAL)
    if simulation:
        _stamp(ax)


def _figure_panel_header(fig, left: float, letter: str, title: str, subtitle: str) -> None:
    """Place an independent panel header and simulation stamp in figure coordinates."""
    fig.text(left, 0.965, f"{letter}  {title}", fontsize=10, fontweight="bold", color=NAVY, va="top")
    fig.text(left, 0.905, subtitle, fontsize=8, color=MID_GRAY, va="top")
    fig.text(
        left + 0.445,
        0.958,
        "SIMULATION",
        fontsize=8,
        fontweight="bold",
        color=NAVY,
        ha="right",
        va="top",
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": COPPER, "linewidth": 0.9},
    )


def _style_axis(ax) -> None:
    ax.tick_params(colors=CHARCOAL, labelsize=8)
    ax.grid(axis="y", color=LIGHT_GRAY, linewidth=0.7, zorder=0)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(MID_GRAY)


def _save(fig, output: Path, stem: str) -> None:
    fig.savefig(output / f"{stem}.png", dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(output / f"{stem}.pdf", bbox_inches="tight", facecolor="white")


def render_matplotlib_figures(table_dir: str | Path, output_dir: str | Path) -> list[Path]:
    """Render four locked composites from precomputed CSV tables."""
    try:
        import matplotlib.pyplot as plt
        from matplotlib.colors import LinearSegmentedColormap
        from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    except ImportError as exc:
        raise RuntimeError(
            "Matplotlib is required for the locked renderer. Run: "
            "python -m pip install -e \".[figures]\" "
            "(or python -m pip install -r requirements-figures.txt), then repeat the figures command."
        ) from exc

    table_dir, output_dir = Path(table_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata = json.loads((table_dir / "figure_metadata.json").read_text(encoding="utf-8"))
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "text.color": CHARCOAL, "axes.labelcolor": CHARCOAL, "pdf.fonttype": 42,
    })
    cmap = LinearSegmentedColormap.from_list("inrg", ["#FFFFFF", "#D9E2E8", COPPER, NAVY])
    generated: list[Path] = []

    # Figure 1
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.8), constrained_layout=True)
    ax = axes[0]
    _panel(
        ax,
        "A",
        "INR-Gate changes the interpretation of non-detection",
        "Protocol decision pathway; harms shown explicitly",
        False,
    )
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    nodes = {r["node_id"]: r for r in _rows(table_dir / "figure1A_decision_nodes.csv")}
    edges = _rows(table_dir / "figure1A_decision_edges.csv")
    for edge in edges:
        source, target = nodes[edge["source"]], nodes[edge["target"]]
        arrow = FancyArrowPatch(
            (float(source["x"]) + 0.07, float(source["y"])),
            (float(target["x"]) - 0.07, float(target["y"])),
            arrowstyle="-|>", mutation_scale=8, linewidth=1, color=MID_GRAY,
            connectionstyle="arc3,rad=0.0",
        )
        ax.add_patch(arrow)
    for node in nodes.values():
        kind = node["kind"]
        if kind == "harm":
            ax.text(
                float(node["x"]),
                float(node["y"]),
                node["label"].replace("\\n", "\n"),
                ha="center",
                va="center",
                fontsize=8,
                color=CHARCOAL,
            )
            continue
        fill = "white" if kind in {"entry", "decision"} else (NAVY if kind == "certify" else "#F2E7DF")
        text_color = "white" if kind == "certify" else CHARCOAL
        patch = FancyBboxPatch(
            (float(node["x"]) - 0.09, float(node["y"]) - 0.09), 0.18, 0.18,
            boxstyle="round,pad=0.015", facecolor=fill,
            edgecolor=NAVY if kind != "abstain" else COPPER, linewidth=1.1,
        )
        ax.add_patch(patch)
        ax.text(
            float(node["x"]),
            float(node["y"]),
            node["label"].replace("\\n", "\n"),
            ha="center",
            va="center",
            fontsize=8,
            color=text_color,
            fontweight="bold" if kind in {"certify", "abstain"} else "normal",
        )

    ax = axes[1]
    cert = _rows(table_dir / "figure1B_certificate.csv")
    _panel(
        ax,
        "B",
        "Worked simultaneous certificate",
        "Synthetic three-locus panel; illustrative 10% threshold, not clinically validated",
    )
    y = list(range(len(cert)))
    bounds = [float(r["clone_fraction_upper_bound"]) for r in cert]
    threshold = float(cert[0]["illustrative_locked_clone_fraction_threshold"])
    ax.barh(y, bounds, color=NAVY, alpha=0.88, height=0.55, zorder=3)
    ax.axvline(threshold, color=COPPER, linestyle="--", linewidth=1.5, label="Illustrative locked threshold")
    ax.set_yticks(y, [r["locus"] for r in cert])
    ax.invert_yaxis()
    ax.set_xlabel("Simultaneous upper clone-fraction bound")
    ax.set_xlim(0, max(threshold * 1.25, max(bounds) * 1.25))
    for yi, value, row in zip(y, bounds, cert):
        ax.text(value + threshold * 0.02, yi, f"{value:.3f}  n={row['effective_molecules']}", va="center", fontsize=8)
    ax.legend(frameon=False, loc="upper right")
    _style_axis(ax)
    _save(fig, output_dir, "figure_1_decision_certificate")
    plt.close(fig)
    generated += [output_dir / "figure_1_decision_certificate.png", output_dir / "figure_1_decision_certificate.pdf"]

    # Figure 2
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.8), constrained_layout=True)
    ax = axes[0]
    calibration = _rows(table_dir / "figure2A_calibration.csv")
    _panel(
        ax,
        "A",
        "Calibration to allocated locus alpha",
        (
            f"Boundary challenge; seed {calibration[0]['seed']}; "
            f"{calibration[0]['replicates']} replicates; illustrative 20/80 split"
        ),
    )
    x = [float(r["allocated_per_locus_alpha"]) for r in calibration]
    y = [float(r["empirical_false_certification_rate"]) for r in calibration]
    low = [v - float(r["ci_lower"]) for v, r in zip(y, calibration)]
    high = [float(r["ci_upper"]) - v for v, r in zip(y, calibration)]
    ax.errorbar(
        x,
        y,
        yerr=[low, high],
        color=NAVY,
        marker="o",
        markerfacecolor="white",
        markeredgewidth=1.2,
        linewidth=1.3,
        capsize=3,
    )
    limit = max(x) * 1.08
    ax.plot([0, limit], [0, limit], color=COPPER, linestyle="--", linewidth=1.2, label="Nominal identity line")
    ax.set(
        xlabel="Allocated per-locus alpha",
        ylabel="Empirical false-certification rate",
        xlim=(0, limit),
        ylim=(0, limit),
    )
    for x_value, y_value, row in zip(x, y, calibration):
        ax.annotate(
            f"total FWER {100 * float(row['nominal_total_family_wise_alpha']):g}%",
            (x_value, y_value), xytext=(4, -11), textcoords="offset points", fontsize=8,
        )
    ax.legend(frameon=False, loc="upper left")
    _style_axis(ax)

    ax = axes[1]
    comp = _rows(table_dir / "figure2B_comparators.csv")
    _panel(
        ax,
        "B",
        "Safety and decision coverage must be read together",
        (
            f"Paired synthetic states; seed {comp[0]['seed']}; "
            f"n={comp[0]['replicates_per_state']} per state"
        ),
    )
    positions = list(range(len(comp)))
    width = 0.35
    risk = [float(r["conditional_false_certification_risk_among_eligible"]) for r in comp]
    coverage = [float(r["decision_coverage_in_true_negative_state"]) for r in comp]
    ax.bar(
        [p - width / 2 for p in positions],
        risk,
        width,
        color=COPPER,
        hatch="//",
        edgecolor=CHARCOAL,
        linewidth=0.4,
        label="Conditional false-certification risk",
    )
    ax.bar(
        [p + width / 2 for p in positions],
        coverage,
        width,
        color=NAVY,
        edgecolor=CHARCOAL,
        linewidth=0.4,
        label="Decision coverage",
    )
    display_labels = {
        "INR-Gate locked": "INR-Gate\nlocked",
        "Naive negative=absent": "Naive negative\n= absent",
        "Fixed molecule depth": "Fixed molecule\ndepth",
        "Total read depth": "Total-read\ndepth",
    }
    ax.set_xticks(positions, [display_labels[r["method"]] for r in comp], rotation=0)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Proportion")
    ax.legend(frameon=False, loc="upper center", ncol=1)
    _style_axis(ax)
    _save(fig, output_dir, "figure_2_calibration_comparators")
    plt.close(fig)
    generated += [
        output_dir / "figure_2_calibration_comparators.png",
        output_dir / "figure_2_calibration_comparators.pdf",
    ]

    # Figure 3
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.8), constrained_layout=True)
    ax = axes[0]
    operating = _rows(table_dir / "figure3A_operating_region.csv")
    taus = sorted({float(r["tumor_fraction_lower_bound"]) for r in operating})
    clones = sorted({float(r["illustrative_clone_fraction_threshold"]) for r in operating})
    matrix = [
        [
            next(
                float(row["minimum_effective_molecules"])
                for row in operating
                if float(row["tumor_fraction_lower_bound"]) == tau
                and float(row["illustrative_clone_fraction_threshold"]) == clone
            )
            for clone in clones
        ]
        for tau in taus
    ]
    _panel(
        ax,
        "A",
        "Independent molecules required for certification",
        (
            f"Bonferroni three-locus panel; seed {metadata['simulation_seed']}; "
            "illustrative 20/80 alpha split"
        ),
    )
    log_matrix = [[math.log10(value) for value in row] for row in matrix]
    image = ax.imshow(log_matrix, origin="lower", aspect="auto", cmap=cmap)
    ax.set_xticks(range(len(clones)), [f"{x:.2f}" for x in clones], rotation=45, ha="right")
    ax.set_yticks(range(len(taus)), [f"{x:.2f}" for x in taus])
    ax.set_xlabel("Illustrative clone-fraction threshold")
    ax.set_ylabel("Tumor-fraction lower bound")
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="Required molecules/locus (log10)")

    ax = axes[1]
    failures = _rows(table_dir / "figure3B_failure_region.csv")
    dropouts = sorted({float(r["locus_dropout_probability"]) for r in failures})
    rhos = sorted({float(r["umi_family_dependence_rho"]) for r in failures})
    fm = [
        [
            next(
                float(row["false_certification_probability_if_ignored"])
                for row in failures
                if float(row["umi_family_dependence_rho"]) == rho
                and float(row["locus_dropout_probability"]) == dropout
            )
            for dropout in dropouts
        ]
        for rho in rhos
    ]
    _panel(
        ax,
        "B",
        "Ignored dropout and UMI dependence create unsafe regions",
        (
            "Synthetic boundary clone; "
            f"n={failures[0]['effective_molecules_assumed']} effective molecules"
        ),
    )
    image = ax.imshow(fm, origin="lower", aspect="auto", cmap=cmap, vmin=0, vmax=max(max(row) for row in fm))
    contour = ax.contour(
        range(len(dropouts)),
        range(len(rhos)),
        fm,
        levels=[float(failures[0]["prespecified_boundary"])],
        colors=[CHARCOAL],
        linewidths=1.4,
    )
    ax.clabel(contour, fmt={float(failures[0]["prespecified_boundary"]): "5% boundary"}, fontsize=8)
    ax.set_xticks(range(len(dropouts)), [f"{x:.2f}" for x in dropouts], rotation=45, ha="right")
    ax.set_yticks(range(len(rhos)), [f"{x:.3f}" for x in rhos])
    ax.set_xlabel("Unrecognized locus dropout probability")
    ax.set_ylabel("UMI-family dependence (rho)")
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="False-certification probability")
    _save(fig, output_dir, "figure_3_operating_failures")
    plt.close(fig)
    generated += [output_dir / "figure_3_operating_failures.png", output_dir / "figure_3_operating_failures.pdf"]

    # Figure 4
    fig = plt.figure(figsize=(7.2, 3.8))
    ax = fig.add_axes([0.19, 0.15, 0.25, 0.68])
    sensitivity = _rows(table_dir / "figure4A_sensitivity.csv")
    _figure_panel_header(
        fig,
        0.02,
        "A",
        "Assumption-sensitive required depth",
        f"One-at-a-time stress tests; log10 molecule depth; seed {metadata['simulation_seed']}",
    )
    y_pos = list(range(len(sensitivity)))
    point = [float(r["minimum_depth_at_reference"]) for r in sensitivity]
    lo = [p - float(r["minimum_depth_interval_low"]) for p, r in zip(point, sensitivity)]
    hi = [float(r["minimum_depth_interval_high"]) - p for p, r in zip(point, sensitivity)]
    ax.errorbar(
        point,
        y_pos,
        xerr=[lo, hi],
        fmt="o",
        color=NAVY,
        markerfacecolor="white",
        ecolor=COPPER,
        capsize=3,
        linewidth=1.4,
    )
    factor_labels = [
        row["factor"].replace(
            "Relative resistant-compartment ",
            "Relative resistant-compartment\n",
        )
        for row in sensitivity
    ]
    ax.set_yticks(y_pos, factor_labels)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("Minimum effective molecules per locus (log scale)")
    _style_axis(ax)

    ax = fig.add_axes([0.57, 0.14, 0.40, 0.47])
    frontier = _rows(table_dir / "figure4B_risk_coverage.csv")
    _figure_panel_header(
        fig,
        0.52,
        "B",
        "Hostile controls cross the safety boundary",
        f"Boundary-positive/true-negative simulations; n={frontier[0]['replicates_per_state']}/state",
    )
    styles = [
        ("INR-Gate locked", "o", "-", True), ("Shuffled tumor fraction", "s", "--", False),
        ("Randomized coverage", "^", ":", False), ("Total read depth", "D", "-.", False),
        ("No tumor-fraction qualification", "v", "--", False), ("Misspecified dependence", "P", ":", False),
    ]
    for index, (method, marker, linestyle, filled) in enumerate(styles):
        selected = sorted(
            (row for row in frontier if row["method"] == method),
            key=lambda row: float(row["family_wise_alpha_setting"]),
        )
        xs = [float(r["decision_coverage_in_true_negative_state"]) for r in selected]
        ys = [float(r["conditional_false_certification_risk_among_eligible"]) for r in selected]
        color = NAVY if index % 2 == 0 else COPPER
        ax.plot(
            xs,
            ys,
            marker=marker,
            linestyle=linestyle,
            color=color,
            markerfacecolor=color if filled else "white",
            linewidth=1.1,
            markersize=4.5,
            label=method,
        )
    boundary = float(frontier[0]["safety_boundary"])
    ax.axhline(boundary, color=CHARCOAL, linestyle="--", linewidth=1)
    max_risk = max(
        float(row["conditional_false_certification_risk_among_eligible"])
        for row in frontier
    )
    ax.set(
        xlabel="Decision coverage in true-negative states",
        ylabel="Conditional risk among eligible boundary-positive states",
        xlim=(0, 1),
        ylim=(0, max(0.2, max_risk * 1.12)),
    )
    ax.text(
        0.01,
        boundary,
        "5% safety boundary",
        transform=ax.get_yaxis_transform(),
        va="bottom",
        fontsize=8,
        color=CHARCOAL,
    )
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        frameon=False,
        fontsize=8,
        ncol=1,
        loc="upper left",
        bbox_to_anchor=(0.56, 0.84),
        borderaxespad=0.0,
        labelspacing=0.25,
        handlelength=2.4,
    )
    _style_axis(ax)
    _save(fig, output_dir, "figure_4_sensitivity_controls")
    plt.close(fig)
    generated += [output_dir / "figure_4_sensitivity_controls.png", output_dir / "figure_4_sensitivity_controls.pdf"]
    return generated
