#!/usr/bin/env python3
"""Rebuild the two step-04 report figures in the step-03 house style.

Style contract copied from ``03-H1-density/outfile/scripts/make_figures.py``:

* ``setup_style(journal="general", lang="en")``;
* 7.0 x 2.9 inch two-panel figures;
* Matplotlib's style-cycle colours, solid/outlined markers, capsize=2;
* ``add_panel_labels`` for lowercase bold panel labels;
* English text inside every figure;
* vector PDF with embedded fonts.

The plot grammar remains specific to step 04: endpoint probabilities use
Wilson intervals, compaction uses replica points plus median/IQR, and the
shared compaction axis is logarithmic because the two model lines span more
than one order of magnitude.

The script reads completed TSV outputs only; it never launches MD or typing.
All project paths are derived from this file's location.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


REPORT_DIR = Path(__file__).resolve().parent
STAGE_DIR = REPORT_DIR.parents[1]
EXPLICIT_DIR = STAGE_DIR / "CDT-explicit-particles-line" / "outfile" / "B-transition"
IMPLICIT_DIR = STAGE_DIR / "CDT-implicit-spring-line" / "outfile" / "P1"
FIG_DIR = REPORT_DIR / "figs"
TABLE_DIR = REPORT_DIR / "tables"

SKILL_SCRIPTS = Path.home() / ".agents" / "skills" / "scipilot-figure-skill" / "scripts"
if SKILL_SCRIPTS.is_dir():
    sys.path.insert(0, str(SKILL_SCRIPTS))

try:
    from export_figure import export_figure
    from layout_tools import add_panel_labels
    from setup_style import setup_style
    from visual_qa import audit_layout, render_preview
except ImportError:  # pragma: no cover - portability fallback
    def setup_style(**_kwargs):
        plt.rcParams.update({
            "figure.figsize": (5.0, 3.5),
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 9,
            "axes.labelsize": 10,
            "axes.titlesize": 11,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
            "lines.linewidth": 1.2,
            "lines.markersize": 5,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        })

    def add_panel_labels(_fig, axes):
        for label, ax in zip("abcdefghijklmnopqrstuvwxyz", axes):
            ax.text(-0.16, 1.06, label, transform=ax.transAxes,
                    fontsize=10, fontweight="bold", va="top")

    def export_figure(fig, basename, formats, dpi, **_kwargs):
        for ext in formats:
            fig.savefig(f"{basename}.{ext}", dpi=dpi, bbox_inches="tight",
                        pad_inches=0.05)

    def audit_layout(_fig):
        return []

    def render_preview(fig, path, dpi=150):
        fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.05)


RNG = np.random.default_rng(20260817)


def read_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    paths = {
        "explicit topology": EXPLICIT_DIR / "periodic_topology_grid100k_summary.tsv",
        "explicit compaction": EXPLICIT_DIR / "compaction.tsv",
        "implicit topology": IMPLICIT_DIR / "periodic_topology_grid100k_summary.tsv",
        "implicit compaction": IMPLICIT_DIR / "compaction.tsv",
    }
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError("missing report input(s):\n" + "\n".join(missing))

    explicit_topology = pd.read_csv(paths["explicit topology"], sep="\t")
    explicit_compaction = pd.read_csv(paths["explicit compaction"], sep="\t", comment="#")
    implicit_topology = pd.read_csv(paths["implicit topology"], sep="\t")
    implicit_compaction = pd.read_csv(paths["implicit compaction"], sep="\t", comment="#")
    explicit_compaction = explicit_compaction[
        explicit_compaction["topo_enabled"].astype(bool)
    ].copy()
    implicit_compaction = implicit_compaction[
        implicit_compaction["topo_enabled"].astype(bool)
    ].copy()

    assert set(explicit_topology["a1"].astype(int)) == {0, 10, 20, 30, 40, 50}
    assert set(implicit_topology["a1"].astype(int)) == {0, 50, 75, 100}
    assert len(explicit_compaction) == 168 and len(implicit_compaction) == 112
    return explicit_topology, explicit_compaction, implicit_topology, implicit_compaction


def write_summary_tables(explicit_topology: pd.DataFrame,
                         explicit_compaction: pd.DataFrame,
                         implicit_topology: pd.DataFrame,
                         implicit_compaction: pd.DataFrame) -> None:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    topology_rows = []
    for line, frame, axis1_name, axis2_name in (
        ("explicit-particles", explicit_topology, "N_prot", "eps_P"),
        ("implicit-spring", implicit_topology, "N_bridge", "k_off"),
    ):
        for row in frame.itertuples(index=False):
            topology_rows.append({
                "line": line,
                "axis1_name": axis1_name,
                "axis1": int(row.a1),
                "axis2_name": axis2_name,
                "axis2": float(row.a2),
                "n": int(row.n),
                "n_endpoint": int(row.n_endpoint),
                "p_endpoint": float(row.p_endpoint),
                "wilson95_lo": float(row.p_endpoint_lo),
                "wilson95_hi": float(row.p_endpoint_hi),
                "persist_steps": int(row.persist),
                "burn_in_steps": int(row.burn_in),
                "sample_every_steps": int(row.sample_every),
            })
    pd.DataFrame(topology_rows).to_csv(
        TABLE_DIR / "topology_endpoint.tsv", sep="\t", index=False
    )

    compaction_rows = []
    for line, frame, axis1_name, axis2_name in (
        ("explicit-particles", explicit_compaction, "N_prot", "eps_P"),
        ("implicit-spring", implicit_compaction, "N_bridge", "k_off"),
    ):
        for (axis1, axis2), group in frame.groupby(["n_bridge", "k_off"], sort=True):
            q = group["phi_eff"].quantile([0.25, 0.5, 0.75])
            compaction_rows.append({
                "line": line,
                "axis1_name": axis1_name,
                "axis1": int(axis1),
                "axis2_name": axis2_name,
                "axis2": float(axis2),
                "n": len(group),
                "phi_q25": q.loc[0.25],
                "phi_median": q.loc[0.5],
                "phi_q75": q.loc[0.75],
                "rg_median": group["rg_mean"].median(),
            })
    pd.DataFrame(compaction_rows).to_csv(
        TABLE_DIR / "compaction_summary.tsv", sep="\t", index=False
    )


def _wilson_error(frame: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    y = frame["p_endpoint"].to_numpy(float)
    lower = y - frame["p_endpoint_lo"].to_numpy(float)
    upper = frame["p_endpoint_hi"].to_numpy(float) - y
    return y, lower, upper


def make_topology_figure(explicit: pd.DataFrame, implicit: pd.DataFrame) -> plt.Figure:
    colours = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    fig, (ax_explicit, ax_implicit) = plt.subplots(
        1, 2, figsize=(7.0, 2.9), sharey=True,
        gridspec_kw={"width_ratios": [1.08, 0.92]},
    )

    # Main explicit grid has n=32.  The n=8 M=50 extension is deliberately
    # outlined and disconnected, matching step 03's treatment of small samples.
    main = explicit[explicit["a1"] <= 40].sort_values("a1")
    exploratory = explicit[explicit["a1"] == 50]
    y, lo, hi = _wilson_error(main)
    ax_explicit.errorbar(main["a1"], y, yerr=[lo, hi], marker="o", ls="-",
                         color=colours[0], capsize=2)
    yx, lox, hix = _wilson_error(exploratory)
    ax_explicit.errorbar(exploratory["a1"], yx, yerr=[lox, hix], marker="o",
                         mfc="none", mec=colours[0], ls="none", color=colours[0],
                         capsize=2)
    ax_explicit.axhline(0.5, color="0.65", lw=0.8, ls=":", zorder=0)
    ax_explicit.text(2, 0.525, "50% crossover", fontsize=6.5, color="0.35",
                     va="bottom")
    ax_explicit.text(47.5, 0.72, r"$n=8$", fontsize=6.5, color="0.35",
                     ha="center")
    ax_explicit.set_xlabel(r"Explicit binders, $N_{\rm prot}$")
    ax_explicit.set_ylabel("Durable-knot probability")
    ax_explicit.set_title("Explicit particles", fontsize=10)
    ax_explicit.set_xlim(-3, 54)
    ax_explicit.set_xticks([0, 10, 20, 30, 40, 50])

    # The implicit scan contains four deliberately sampled bridge counts.  Plot
    # them at equal categorical spacing so the zero-bridge control does not
    # create an empty half-panel; the tick labels retain the actual counts.
    sampled_counts = np.array([0, 50, 75, 100], dtype=int)
    sampled_positions = {count: pos for pos, count in enumerate(sampled_counts)}
    control = implicit[implicit["a1"] == 0]
    yc, loc, hic = _wilson_error(control)
    ax_implicit.errorbar([sampled_positions[0]], yc, yerr=[loc, hic], marker="D",
                         ls="none", color="0.50", capsize=2)
    ax_implicit.text(0.14, 0.11, "no bridges", fontsize=6.5, color="0.35",
                     ha="left", va="center")
    for koff, shift, marker, linestyle, colour in (
        (0.02, -0.045, "o", "-", colours[1]),
        (0.2, 0.045, "s", "--", colours[2]),
    ):
        frame = implicit[(implicit["a1"] > 0) & np.isclose(implicit["a2"], koff)]
        frame = frame.sort_values("a1")
        xpos = np.array([sampled_positions[int(count)] for count in frame["a1"]]) + shift
        y, lo, hi = _wilson_error(frame)
        ax_implicit.errorbar(xpos, y, yerr=[lo, hi], marker=marker,
                             ls=linestyle, color=colour, capsize=2)
    ax_implicit.text(1.11, 1.025, r"$k_{\rm off}=0.02$", fontsize=6.5,
                     color=colours[1], va="center")
    ax_implicit.text(1.11, 0.89, r"$k_{\rm off}=0.2$", fontsize=6.5,
                     color=colours[2], va="center")
    ax_implicit.set_xlabel(r"Sampled bridge count, $N_{\rm bridge}$")
    ax_implicit.set_title("Implicit springs", fontsize=10)
    ax_implicit.set_xlim(-0.22, 3.42)
    ax_implicit.set_xticks(np.arange(4), sampled_counts)

    for ax in (ax_explicit, ax_implicit):
        ax.set_ylim(0, 1.07)
    add_panel_labels(fig, [ax_explicit, ax_implicit])
    return fig


def _median_iqr(frame: pd.DataFrame, axis1: int, axis2: float | None = None
                ) -> tuple[float, float, float]:
    selected = frame[frame["n_bridge"] == axis1]
    if axis2 is not None:
        selected = selected[np.isclose(selected["k_off"], axis2)]
    q = selected["phi_eff"].quantile([0.25, 0.5, 0.75])
    return float(q.loc[0.5]), float(q.loc[0.5] - q.loc[0.25]), float(q.loc[0.75] - q.loc[0.5])


def make_compaction_figure(explicit: pd.DataFrame, implicit: pd.DataFrame) -> plt.Figure:
    colours = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    fig, (ax_explicit, ax_implicit) = plt.subplots(
        1, 2, figsize=(7.0, 2.9), sharey=True,
        gridspec_kw={"width_ratios": [1.08, 0.92]},
    )

    explicit_x = np.array([0, 10, 20, 30, 40, 50], dtype=float)
    med, low, high = zip(*[_median_iqr(explicit, int(x)) for x in explicit_x])
    ax_explicit.errorbar(explicit_x, med, yerr=[low, high], marker="o", ms=5.5,
                         ls="-", lw=1.4, elinewidth=0.9, color=colours[0],
                         capsize=2, zorder=3)
    for x in explicit_x:
        values = explicit[explicit["n_bridge"] == x]["phi_eff"].to_numpy(float)
        jitter = RNG.uniform(-0.55, 0.55, len(values))
        ax_explicit.plot(x + jitter, values, "o", ms=3, mfc="none", mec=colours[0],
                         mew=0.65, alpha=0.30, ls="none", zorder=1)
    ax_explicit.set_xlabel(r"Explicit binders, $N_{\rm prot}$")
    ax_explicit.set_ylabel(r"$\phi_{\rm eff}$")
    ax_explicit.set_title("Explicit particles", fontsize=10)
    ax_explicit.set_xlim(-3, 53)
    ax_explicit.set_xticks([0, 10, 20, 30, 40, 50])

    sampled_counts = np.array([0, 50, 75, 100], dtype=int)
    sampled_positions = {count: pos for pos, count in enumerate(sampled_counts)}
    control_values = implicit[implicit["n_bridge"] == 0]["phi_eff"].to_numpy(float)
    control_med, control_low, control_high = _median_iqr(implicit, 0)
    ax_implicit.errorbar([sampled_positions[0]], [control_med],
                         yerr=[[control_low], [control_high]], marker="D", ms=5.5,
                         ls="none", elinewidth=0.9, color="0.50", capsize=2, zorder=3)
    ax_implicit.plot(RNG.uniform(-0.045, 0.045, len(control_values)), control_values,
                     "D", ms=3, mfc="none", mec="0.50", mew=0.65,
                     alpha=0.30, ls="none")
    ax_implicit.text(0.13, 0.00155, "no bridges", fontsize=6.5, color="0.35",
                     ha="left", va="center")
    for koff, shift, marker, linestyle, colour in (
        (0.02, -0.055, "o", "-", colours[1]),
        (0.2, 0.055, "s", "--", colours[2]),
    ):
        counts = np.array([50, 75, 100], dtype=int)
        xs = np.array([sampled_positions[int(count)] for count in counts], dtype=float) + shift
        stats = [_median_iqr(implicit, int(count), koff) for count in counts]
        med, low, high = zip(*stats)
        ax_implicit.errorbar(xs, med, yerr=[low, high], marker=marker, ms=5.5,
                             ls=linestyle, lw=1.4, elinewidth=0.9, color=colour,
                             capsize=2, zorder=3)
        for count, xpos in zip(counts, xs):
            values = implicit[(implicit["n_bridge"] == count)
                              & np.isclose(implicit["k_off"], koff)]["phi_eff"].to_numpy(float)
            jitter = RNG.uniform(-0.035, 0.035, len(values))
            ax_implicit.plot(xpos + jitter, values, marker, ms=3, mfc="none",
                             mec=colour, mew=0.65, alpha=0.30, ls="none", zorder=1)
    ax_implicit.text(3.12, 0.041, r"$k_{\rm off}=0.2$", fontsize=6.5,
                     color=colours[2], va="center")
    ax_implicit.text(3.12, 0.029, r"$k_{\rm off}=0.02$", fontsize=6.5,
                     color=colours[1], va="center")
    ax_implicit.set_xlabel(r"Sampled bridge count, $N_{\rm bridge}$")
    ax_implicit.set_title("Implicit springs", fontsize=10)
    ax_implicit.set_xlim(-0.22, 3.68)
    ax_implicit.set_xticks(np.arange(4), sampled_counts)

    for ax in (ax_explicit, ax_implicit):
        ax.set_yscale("log")
        ax.axhline(0.007, color="0.55", lw=0.8, ls=":", zorder=0)
        ax.set_ylim(0.0012, 0.055)
        ax.minorticks_off()
    ticks = [0.002, 0.005, 0.01, 0.02, 0.05]
    ax_explicit.set_yticks(ticks)
    ax_explicit.set_yticklabels(["0.002", "0.005", "0.01", "0.02", "0.05"])
    ax_implicit.text(0.13, 0.00735, "Step 03 sign change", fontsize=6.5,
                     color="0.35", ha="left", va="bottom")
    add_panel_labels(fig, [ax_explicit, ax_implicit])
    return fig


def main() -> None:
    # This is intentionally identical to the step-03 style call.
    setup_style(journal="general", lang="en")
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    explicit_topology, explicit_compaction, implicit_topology, implicit_compaction = read_inputs()
    write_summary_tables(explicit_topology, explicit_compaction,
                         implicit_topology, implicit_compaction)

    figures = [
        (make_topology_figure(explicit_topology, implicit_topology), "fig1_topology"),
        (make_compaction_figure(explicit_compaction, implicit_compaction), "fig2_compaction"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        for fig, name in figures:
            render_preview(fig, str(Path(tmp) / f"{name}.png"))
            print(f"[{name}] layout audit: {audit_layout(fig)}")
            # Keep a deterministic preview beside the PDF for visual review;
            # it remains ignored by git.
            render_preview(fig, str(FIG_DIR / f"{name}_preview.png"), dpi=180)

    for fig, name in figures:
        export_figure(fig, str(FIG_DIR / name), formats=["pdf", "svg", "png"],
                      dpi=300, grayscale_preview=True)
        plt.close(fig)
    print(f"report figures written to {FIG_DIR}")


if __name__ == "__main__":
    main()
