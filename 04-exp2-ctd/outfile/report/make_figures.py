#!/usr/bin/env python3
"""Generate the two figures and compact data tables for the step-04 report.

The script resolves every project path from its own location.  It may therefore
be run from any working directory after the repository has been moved or
renamed::

    "${ANALYSIS_PY}" 04-exp2-ctd/outfile/report/make_figures.py

Only completed production outputs are read; no MD or knot typing is triggered.
"""

from __future__ import annotations

import sys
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

# Use SciPilot's publication presets and QA when the skill is installed.  The
# fallback keeps this report script portable on a machine without that skill.
SKILL_SCRIPTS = Path.home() / ".agents" / "skills" / "scipilot-figure-skill" / "scripts"
if SKILL_SCRIPTS.is_dir():
    sys.path.insert(0, str(SKILL_SCRIPTS))

try:
    from export_figure import export_figure
    from setup_style import setup_style
    from visual_qa import audit_layout, print_report, render_preview
except ImportError:  # pragma: no cover - only used outside the project machine
    def setup_style(**_kwargs):
        plt.rcParams.update({
            "font.size": 8,
            "axes.labelsize": 8,
            "legend.fontsize": 7,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        })

    def export_figure(fig, basename, formats, size_inches, dpi, **_kwargs):
        fig.set_size_inches(*size_inches)
        out = []
        for ext in formats:
            path = f"{basename}.{ext}"
            fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.05)
            out.append(path)
        return out

    def audit_layout(_fig):
        return []

    def print_report(issues):
        print("layout QA:", issues or "PASS")

    def render_preview(fig, path, dpi=180):
        fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.05)
        return path


BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
GRAY = "#777777"
BLACK = "#222222"
RNG = np.random.default_rng(20260817)


def read_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Read and minimally validate the four source tables."""
    paths = {
        "explicit topology": EXPLICIT_DIR / "periodic_topology_grid100k_summary.tsv",
        "explicit compaction": EXPLICIT_DIR / "compaction.tsv",
        "implicit topology": IMPLICIT_DIR / "periodic_topology_grid100k_summary.tsv",
        "implicit compaction": IMPLICIT_DIR / "compaction.tsv",
    }
    missing = [str(p) for p in paths.values() if not p.is_file()]
    if missing:
        raise FileNotFoundError("missing report input(s):\n" + "\n".join(missing))

    et = pd.read_csv(paths["explicit topology"], sep="\t")
    ec = pd.read_csv(paths["explicit compaction"], sep="\t", comment="#")
    it = pd.read_csv(paths["implicit topology"], sep="\t")
    ic = pd.read_csv(paths["implicit compaction"], sep="\t", comment="#")
    ec = ec[ec["topo_enabled"].astype(bool)].copy()
    ic = ic[ic["topo_enabled"].astype(bool)].copy()

    assert set(et["a1"].astype(int)) == {0, 10, 20, 30, 40, 50}
    assert set(it["a1"].astype(int)) == {0, 50, 75, 100}
    assert len(ec) == 168 and len(ic) == 112
    return et, ec, it, ic


def write_summary_tables(et: pd.DataFrame, ec: pd.DataFrame,
                         it: pd.DataFrame, ic: pd.DataFrame) -> None:
    """Write the exact numbers used by the report figures."""
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    rows = []
    for line, frame, axis1, axis2 in (
        ("explicit-particles", et, "N_prot", "eps_P"),
        ("implicit-spring", it, "N_bridge", "k_off"),
    ):
        for r in frame.itertuples(index=False):
            rows.append({
                "line": line,
                "axis1_name": axis1,
                "axis1": int(r.a1),
                "axis2_name": axis2,
                "axis2": float(r.a2),
                "n": int(r.n),
                "n_endpoint": int(r.n_endpoint),
                "p_endpoint": float(r.p_endpoint),
                "wilson95_lo": float(r.p_endpoint_lo),
                "wilson95_hi": float(r.p_endpoint_hi),
                "persist_steps": int(r.persist),
                "burn_in_steps": int(r.burn_in),
                "sample_every_steps": int(r.sample_every),
            })
    pd.DataFrame(rows).to_csv(TABLE_DIR / "topology_endpoint.tsv", sep="\t", index=False)

    rows = []
    for line, frame, axis1_name, axis2_name in (
        ("explicit-particles", ec, "N_prot", "eps_P"),
        ("implicit-spring", ic, "N_bridge", "k_off"),
    ):
        for (a1, a2), group in frame.groupby(["n_bridge", "k_off"], sort=True):
            q = group["phi_eff"].quantile([0.25, 0.5, 0.75])
            rows.append({
                "line": line,
                "axis1_name": axis1_name,
                "axis1": int(a1),
                "axis2_name": axis2_name,
                "axis2": float(a2),
                "n": len(group),
                "phi_q25": q.loc[0.25],
                "phi_median": q.loc[0.5],
                "phi_q75": q.loc[0.75],
                "rg_median": group["rg_mean"].median(),
            })
    pd.DataFrame(rows).to_csv(TABLE_DIR / "compaction_summary.tsv", sep="\t", index=False)


def _endpoint_panel(ax, frame: pd.DataFrame, *, explicit: bool) -> None:
    """Plot one endpoint-resistant probability panel with Wilson intervals."""
    if explicit:
        f = frame.sort_values("a1")
        x = f["a1"].to_numpy(float)
        y = f["p_endpoint"].to_numpy(float)
        lo = y - f["p_endpoint_lo"].to_numpy(float)
        hi = f["p_endpoint_hi"].to_numpy(float) - y
        ax.errorbar(x, y, yerr=[lo, hi], color=BLUE, marker="o", ls="-",
                    capsize=2.5, lw=1.3, ms=4.5, label=r"$\epsilon_P=3.5\,k_BT$")
        for row in f.itertuples(index=False):
            ax.annotate(f"{row.n_endpoint}/{row.n}", (row.a1, row.p_endpoint),
                        xytext=(0, 7 if row.p_endpoint < 0.82 else -12),
                        textcoords="offset points", ha="center", fontsize=6.2)
        ax.axvspan(20, 30, color=BLUE, alpha=0.08, lw=0)
        ax.set_xlabel("显式 protein 数 $N_{prot}$")
        ax.set_title("显式粒子：出现 cooperative crossover")
        ax.set_xlim(-3, 53)
        ax.set_xticks([0, 10, 20, 30, 40, 50])
        ax.text(0.98, 0.05, "$N_{prot}=50$: exploratory, $n=8$",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=6.2, color=GRAY)
    else:
        control = frame[frame["a1"] == 0].iloc[0]
        ax.errorbar([0], [control.p_endpoint],
                    yerr=[[control.p_endpoint - control.p_endpoint_lo],
                          [control.p_endpoint_hi - control.p_endpoint]],
                    color=GRAY, marker="D", ls="none", capsize=2.5, ms=4.5,
                    label="无桥对照")
        ax.annotate(f"{int(control.n_endpoint)}/{int(control.n)}",
                    (0, control.p_endpoint), xytext=(0, 7), textcoords="offset points",
                    ha="center", fontsize=6.2)
        for koff, color, marker, ls, label in (
            (0.02, ORANGE, "o", "-", r"$k_{off}=0.02$"),
            (0.2, GREEN, "s", "--", r"$k_{off}=0.2$"),
        ):
            f = frame[(frame["a1"] > 0) & np.isclose(frame["a2"], koff)].sort_values("a1")
            x = f["a1"].to_numpy(float)
            y = f["p_endpoint"].to_numpy(float)
            lo = y - f["p_endpoint_lo"].to_numpy(float)
            hi = f["p_endpoint_hi"].to_numpy(float) - y
            ax.errorbar(x, y, yerr=[lo, hi], color=color, marker=marker, ls=ls,
                        capsize=2.5, lw=1.2, ms=4.2, label=label)
            for row in f.itertuples(index=False):
                xoff, ha = ((-7, "right") if np.isclose(koff, 0.02)
                            else (7, "left"))
                ax.annotate(f"{row.n_endpoint}/{row.n}", (row.a1, row.p_endpoint),
                            xytext=(xoff, -12 if row.p_endpoint > 0.85 else 7),
                            textcoords="offset points", ha=ha, fontsize=6.0,
                            color=color)
        ax.set_xlabel("动态 bridge 数 $N_{bridge}$")
        ax.set_title("隐式 spring：当前网格已接近饱和")
        ax.set_xlim(-6, 106)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.legend(frameon=False, loc="lower right", handlelength=2.4)

    ax.set_ylim(0, 1.08)
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.grid(axis="y", color="#dddddd", lw=0.55, zorder=0)


def make_endpoint_figure(et: pd.DataFrame, it: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True,
                             constrained_layout=True)
    _endpoint_panel(axes[0], et, explicit=True)
    _endpoint_panel(axes[1], it, explicit=False)
    axes[0].set_ylabel("终点 durable-knot 概率")
    for label, ax in zip(("a", "b"), axes):
        ax.text(-0.13, 1.06, label, transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="top")
    issues = audit_layout(fig)
    print_report(issues)
    render_preview(fig, str(FIG_DIR / "fig1_topology_preview.png"), dpi=180)
    export_figure(fig, str(FIG_DIR / "fig1_topology"), formats=["pdf", "png"],
                  size_inches=(7.2, 3.0), dpi=400, grayscale_preview=True)
    plt.close(fig)


def _box_and_points(ax, groups: list[np.ndarray], positions: list[float],
                    colors: list[str], *, width: float) -> None:
    bp = ax.boxplot(groups, positions=positions, widths=width, patch_artist=True,
                    showfliers=False, whis=(5, 95), manage_ticks=False,
                    medianprops={"color": BLACK, "lw": 1.1},
                    whiskerprops={"color": GRAY, "lw": 0.8},
                    capprops={"color": GRAY, "lw": 0.8})
    for patch, color in zip(bp["boxes"], colors):
        patch.set(facecolor=color, edgecolor=color, alpha=0.20, linewidth=1.0)
    for values, pos, color in zip(groups, positions, colors):
        jitter = RNG.uniform(-0.28 * width, 0.28 * width, len(values))
        ax.scatter(pos + jitter, values, s=10, facecolors="white", edgecolors=color,
                   linewidths=0.65, alpha=0.78, zorder=3)


def make_compaction_figure(ec: pd.DataFrame, ic: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.15), sharey=True,
                             constrained_layout=True)

    explicit_groups = []
    explicit_pos = []
    for n in [0, 10, 20, 30, 40, 50]:
        g = ec[ec["n_bridge"] == n]["phi_eff"].to_numpy(float)
        explicit_groups.append(g)
        explicit_pos.append(float(n))
    _box_and_points(axes[0], explicit_groups, explicit_pos, [BLUE] * 6, width=6.0)
    axes[0].set_xlim(-6, 56)
    axes[0].set_xticks([0, 10, 20, 30, 40, 50])
    axes[0].set_xlabel("显式 protein 数 $N_{prot}$")
    axes[0].set_title("显式粒子：压实随 protein 数增强")

    control = ic[ic["n_bridge"] == 0]["phi_eff"].to_numpy(float)
    groups = [control]
    positions = [0.0]
    colors = [GRAY]
    for n in [50, 75, 100]:
        for koff, shift, color in ((0.02, -3.5, ORANGE), (0.2, 3.5, GREEN)):
            groups.append(ic[(ic["n_bridge"] == n) & np.isclose(ic["k_off"], koff)]
                          ["phi_eff"].to_numpy(float))
            positions.append(n + shift)
            colors.append(color)
    _box_and_points(axes[1], groups, positions, colors, width=5.4)
    axes[1].set_xlim(-8, 108)
    axes[1].set_xticks([0, 50, 75, 100])
    axes[1].set_xlabel("动态 bridge 数 $N_{bridge}$")
    axes[1].set_title("隐式 spring：桥数与驻留时间共同调节压实")
    axes[1].plot([], [], color=ORANGE, marker="o", ls="none", label=r"$k_{off}=0.02$")
    axes[1].plot([], [], color=GREEN, marker="s", ls="none", label=r"$k_{off}=0.2$")
    axes[1].legend(frameon=False, loc="upper left")

    for ax in axes:
        ax.axhline(0.007, color=BLACK, ls=(0, (3, 2)), lw=0.9, alpha=0.75)
        ax.set_ylim(0, 0.05)
        ax.grid(axis="y", color="#dddddd", lw=0.55, zorder=0)
    axes[0].set_ylabel(r"有效填充分数 $\phi_{eff}$")
    axes[0].text(0.98, 0.96, "虚线：03 中 $B_{topo}$ 变号附近",
                 transform=axes[0].transAxes, ha="right", va="top", fontsize=6.2)
    for label, ax in zip(("a", "b"), axes):
        ax.text(-0.13, 1.06, label, transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="top")

    issues = audit_layout(fig)
    print_report(issues)
    render_preview(fig, str(FIG_DIR / "fig2_compaction_preview.png"), dpi=180)
    export_figure(fig, str(FIG_DIR / "fig2_compaction"), formats=["pdf", "png"],
                  size_inches=(7.2, 3.15), dpi=400, grayscale_preview=True)
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    setup_style(journal="nature", lang="zh", use_sciplots=False)
    et, ec, it, ic = read_inputs()
    write_summary_tables(et, ec, it, ic)
    make_endpoint_figure(et, it)
    make_compaction_figure(ec, ic)
    print(f"report figures written to {FIG_DIR}")


if __name__ == "__main__":
    main()
