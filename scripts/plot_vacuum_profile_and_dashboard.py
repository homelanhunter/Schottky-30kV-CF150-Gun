#!/usr/bin/env python3
"""
Generates high-DPI 2D Cross-Section Vacuum Simulation Maps (with logarithmic Reference
Colorbar in Torr & mbar), E-7 Iterative Convergence & Transient Plots, and a Standalone
Zero-Dependency Interactive HTML Vacuum Profile Simulator for Schottky_30kV_CF150_Gun v2.1
(Agilent 25L Diode + Agilent 20L StarCell + Bottom Ø16 mm AS568-117 Viton 75 O-ring).

Outputs:
  - results/vacuum_profile_cross_section_ambient.png
  - results/vacuum_E7_iteration_and_comparison.png
  - results/Schottky_v21_Viton75_Vacuum_Profile.html
"""

from __future__ import annotations

import json
import math
import os
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle, Polygon, Circle, FancyBboxPatch
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FuncFormatter


def log_fmt_10(x, _pos):
    if x <= 0:
        return ""
    exp = int(round(math.log10(x)))
    return rf"$10^{{{exp}}}$"


LOG_FMT = FuncFormatter(log_fmt_10)

plt.rcParams["font.sans-serif"] = ["Microsoft JhengHei", "DejaVu Sans"]
plt.rcParams["mathtext.fontset"] = "dejavusans"
plt.rcParams["mathtext.rm"] = "DejaVu Sans"
plt.rcParams["mathtext.it"] = "DejaVu Sans:italic"
plt.rcParams["mathtext.bf"] = "DejaVu Sans:bold"
plt.rcParams["mathtext.default"] = "rm"
plt.rcParams["axes.unicode_minus"] = False

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPEC_PATH = os.path.join(ROOT, "config", "vacuum_seal_viton75_spec.json")
RES_PATH = os.path.join(ROOT, "results", "uhv_viton75_iteration_and_tpmc.json")
OUT_HERO_PNG = os.path.join(ROOT, "results", "vacuum_profile_cross_section_ambient.png")
OUT_COMP_PNG = os.path.join(ROOT, "results", "vacuum_E7_iteration_and_comparison.png")
OUT_HTML = os.path.join(ROOT, "results", "Schottky_v21_Viton75_Vacuum_Profile.html")


def draw_gun_cad_overlay(ax, show_labels=True, compact=False):
    """Draw exact Schottky_30kV_CF150_Gun v2.1 (CF100 OD 152.4 x H 397 mm) mechanical cross-section."""
    wall_c = "#475569"
    flange_c = "#64748b"
    cer_c = "#cbd5e1"
    cu_c = "#ea580c"
    mu_c = "#a855f7"
    cl_c = "#3b82f6"
    coil_c = "#f97316"
    elec_hv = "#ef4444"
    elec_mo = "#ec4899"
    elec_aic = "#10b981"
    elec_an = "#84cc16"
    viton_c = "#f43f5e"

    # 1. Top Flush CF100 Lid (z=0..19.8, r=15.5..76.2)
    for sgn in (-1, 1):
        ax.add_patch(Rectangle((sgn * 15.5 if sgn > 0 else -76.2, 0.0), 60.7, 19.8, fc=flange_c, ec="#0f172a", lw=0.8, zorder=5))
        # Top CF100 collar (z=19.8..34.0, r=50..76.2)
        ax.add_patch(Rectangle((50.0 if sgn > 0 else -76.2, 19.8), 26.2, 14.2, fc=wall_c, ec="#0f172a", lw=0.7, zorder=5))
        # Top CF100 OFHC Copper Gasket (z=18.8..20.8, r=50.8..60.0)
        ax.add_patch(Rectangle((50.8 if sgn > 0 else -60.0, 18.8), 9.2, 2.0, fc=cu_c, ec="#7c2d12", lw=0.6, zorder=7))
        # Upper SS316L Wall (r=70..73, z=34..219.2)
        ax.add_patch(Rectangle((70.0 if sgn > 0 else -73.0, 34.0), 3.0, 185.2, fc=wall_c, ec="#0f172a", lw=0.6, zorder=5))
        # Upper step plate (z=215.2..219.2, r=8..73)
        ax.add_patch(Rectangle((8.0 if sgn > 0 else -73.0, 215.2), 65.0, 4.0, fc=wall_c, ec="#0f172a", lw=0.6, zorder=5))
        # Upper 2.0 mm Mu-metal Clamshell (r=74.2..76.2, z=34..219.2)
        ax.add_patch(Rectangle((74.2 if sgn > 0 else -76.2, 34.0), 2.0, 185.2, fc=mu_c, ec="#581c87", lw=0.5, alpha=0.85, zorder=5))

        # Mid CL Vacuum Liner (r=8..10, z=215.2..293.2)
        ax.add_patch(Rectangle((8.0 if sgn > 0 else -10.0, 215.2), 2.0, 78.0, fc="#334155", ec="#0f172a", lw=0.6, zorder=5))
        # Mid Dry CL 50-Permalloy Yoke (r=10.5..76.2, z=219.2..289.2) + Copper Coil (r=17.2..62.5, z=228..280.4)
        ax.add_patch(Rectangle((10.5 if sgn > 0 else -76.2, 219.2), 65.7, 70.0, fc=cl_c, ec="#1e3a8a", lw=0.7, alpha=0.85, zorder=4))
        ax.add_patch(Rectangle((17.2 if sgn > 0 else -62.5, 228.0), 45.3, 52.4, fc=coil_c, ec="#9a3412", lw=0.6, alpha=0.9, zorder=5))
        # Removable Ø0.80 x 1.0 mm Differential Aperture Cartridge (z=253.7..254.7, r=0.4..8.0)
        ax.add_patch(Rectangle((0.4 if sgn > 0 else -8.0, 253.7), 7.6, 1.5, fc="#facc15", ec="#854d0e", lw=0.7, zorder=8))

        # Lower step plate (z=289.2..293.2, r=8..73)
        ax.add_patch(Rectangle((8.0 if sgn > 0 else -73.0, 289.2), 65.0, 4.0, fc=wall_c, ec="#0f172a", lw=0.6, zorder=5))
        # Lower SS316L Wall (r=70..73, z=289.2..363.0)
        ax.add_patch(Rectangle((70.0 if sgn > 0 else -73.0, 289.2), 3.0, 73.8, fc=wall_c, ec="#0f172a", lw=0.6, zorder=5))
        # Lower 2.0 mm Mu-metal Clamshell (r=74.2..76.2, z=289.2..363.0)
        ax.add_patch(Rectangle((74.2 if sgn > 0 else -76.2, 289.2), 2.0, 73.8, fc=mu_c, ec="#581c87", lw=0.5, alpha=0.85, zorder=5))
        # Lower CF100 collar (z=363.0..377.2, r=50..76.2)
        ax.add_patch(Rectangle((50.0 if sgn > 0 else -76.2, 363.0), 26.2, 14.2, fc=wall_c, ec="#0f172a", lw=0.7, zorder=5))
        # Bottom CF100 OFHC Copper Gasket (z=376.2..378.2, r=50.8..60.0)
        ax.add_patch(Rectangle((50.8 if sgn > 0 else -60.0, 376.2), 9.2, 2.0, fc=cu_c, ec="#7c2d12", lw=0.6, zorder=7))
        # Bottom Flush CF100 Flange (z=377.2..397.0, r=8.0..76.2) -> center Ø16.0 mm exit bore!
        ax.add_patch(Rectangle((8.0 if sgn > 0 else -76.2, 377.2), 68.2, 19.8, fc=flange_c, ec="#0f172a", lw=0.8, zorder=5))

        # AS568-117 Viton 75 O-ring inside machined face-seal groove (r=10.05..13.6, z=395.05..397.0)
        ax.add_patch(Rectangle((10.05 if sgn > 0 else -13.6, 395.05), 3.55, 1.95, fc="#1e293b", ec="#0f172a", lw=0.5, zorder=6))
        ax.add_patch(Circle((sgn * 11.45, 396.02), 1.31, fc=viton_c, ec="#881337", lw=0.8, zorder=9))

        # Outer 45-deg Staggered Louver Shield (r=62.5..65.0, z=34..179, dashed open band 102..179)
        ax.add_patch(Rectangle((62.5 if sgn > 0 else -65.0, 34.0), 2.5, 58.0, fc="#fb923c", ec="#9a3412", lw=0.5, alpha=0.85, zorder=6))
        ax.add_patch(Rectangle((62.5 if sgn > 0 else -65.0, 102.0), 2.5, 77.0, fc="none", ec="#fb923c", lw=1.2, ls="--", zorder=6))

        # Grounded Anode Vented Cone (z=176..183, r=0.9..70, gaps at r=32..52)
        ax.add_patch(Rectangle((0.9 if sgn > 0 else -30.0, 176.5), 29.1, 5.5, fc=elec_an, ec="#365314", lw=0.6, zorder=6))
        ax.add_patch(Rectangle((54.0 if sgn > 0 else -70.0, 178.5), 16.0, 4.5, fc=elec_an, ec="#365314", lw=0.6, zorder=6))

        # 7-Hole GA Guideway & Strip (z=195..199)
        ax.add_patch(Rectangle((2.5 if sgn > 0 else -18.0, 195.6), 15.5, 3.2, fc="#fde047", ec="#854d0e", lw=0.5, zorder=6))

    # Bottom Blanking Cap / Interface Plate compressing the AS568-117 Viton 75 O-ring (z=397..406, r=-24..+24)
    ax.add_patch(Rectangle((-24.0, 397.0), 48.0, 8.5, fc="#94a3b8", ec="#0f172a", lw=0.9, zorder=7))

    # Central HVFT Ceramic + Electrodes (symmetric)
    # R30 Air-side Boss & Plug (z=-26..0)
    ax.add_patch(Rectangle((-23.0, -24.0), 46.0, 24.0, fc="#0284c7", ec="#0f172a", lw=0.7, zorder=5))
    ax.add_patch(Rectangle((-10.0, -34.0), 20.0, 106.0, fc="#f59e0b", ec="#78350f", lw=0.6, zorder=6))
    # Main Al2O3 Corrugated Ceramic (z=24..95, r=10.5..19.5)
    ax.add_patch(Rectangle((-18.5, 24.0), 37.0, 71.0, fc=cer_c, ec="#334155", lw=0.7, zorder=5))
    # HV Cathode Pedestal (-30 kV, z=95..111.5, r=25) + Skirt
    ax.add_patch(Rectangle((-25.0, 95.0), 50.0, 16.5, fc=elec_hv, ec="#7f1d1d", lw=0.7, zorder=6))
    for sgn in (-1, 1):
        ax.add_patch(Rectangle((25.4 if sgn > 0 else -27.6, 102.0), 2.2, 29.0, fc=elec_hv, ec="#7f1d1d", lw=0.5, zorder=6))
    # Suppressor & DENKA 174C Tip (z=111.5..130.4, r=8.7)
    ax.add_patch(Rectangle((-8.7, 111.5), 17.4, 18.6, fc="#eab308", ec="#713f12", lw=0.6, zorder=7))
    ax.plot([0, 0], [128.0, 130.4], color="#fef08a", lw=1.6, zorder=8)
    # Mo Extractor (z=130.9..134.5, r=0.2..23.6)
    for sgn in (-1, 1):
        ax.add_patch(Rectangle((0.3 if sgn > 0 else -23.6, 130.9), 23.3, 3.6, fc=elec_mo, ec="#831843", lw=0.6, zorder=7))
    # Floating AIC (z=144..158.5, r=3.0..28.4)
    for sgn in (-1, 1):
        ax.add_patch(Rectangle((3.0 if sgn > 0 else -28.4, 144.0), 25.4, 14.5, fc=elec_aic, ec="#064e3b", lw=0.6, zorder=7))

    # Upper CF35 Pump Port (+X, z=140, R=19 -> wall at z=119..121 and 159..161, x=70..110) + Agilent 25L Diode box
    for yoff in (-21.0, 19.0):
        ax.add_patch(Rectangle((70.0, 140.0 + yoff), 40.0, 2.0, fc="#38bdf8", ec="#0369a1", lw=0.7, zorder=6))
    # Upper CF35 Flange + Agilent 25L Diode
    ax.add_patch(Rectangle((104.0, 140.0 - 34.0), 6.0, 15.0, fc="#0284c7", ec="#0f172a", lw=0.6, zorder=6))
    ax.add_patch(Rectangle((104.0, 140.0 + 19.0), 6.0, 15.0, fc="#0284c7", ec="#0f172a", lw=0.6, zorder=6))
    ax.add_patch(FancyBboxPatch((110.5, 140.0 - 34.0), 30.0 if compact else 32.0, 68.0, boxstyle="round,pad=1.5", fc="#1e3a5f", ec="#38bdf8", lw=1.2, zorder=7))
    ax.text(125.5 if compact else 126.5, 140.0, "Agilent\nDiode\n25 L/s" if compact else "Agilent\nVacIon Plus\n25 L/s\nDiode",
            color="#e0f2fe", ha="center", va="center", fontsize=7.0 if compact else 8.0, fontweight="bold", zorder=8)

    # Lower CF35 Pump Port (-X unfolded from +Y 90 deg, z=332, R=19, x=-110..-70) + Agilent 20L StarCell box
    for yoff in (-21.0, 19.0):
        ax.add_patch(Rectangle((-110.0, 332.0 + yoff), 40.0, 2.0, fc="#2dd4bf", ec="#0f766e", lw=0.7, zorder=6))
    ax.add_patch(Rectangle((-110.0, 332.0 - 34.0), 6.0, 15.0, fc="#0d9488", ec="#0f172a", lw=0.6, zorder=6))
    ax.add_patch(Rectangle((-110.0, 332.0 + 19.0), 6.0, 15.0, fc="#0d9488", ec="#0f172a", lw=0.6, zorder=6))
    ax.add_patch(FancyBboxPatch((-140.5 if compact else -142.5, 332.0 - 34.0), 30.0 if compact else 32.0, 68.0, boxstyle="round,pad=1.5", fc="#134e4a", ec="#2dd4bf", lw=1.2, zorder=7))
    ax.text(-125.5 if compact else -126.5, 332.0, "Agilent\nStarCell\n20 L/s" if compact else "Agilent\nVacIon Plus\n20 L/s\nStarCell\n(+Y展開)",
            color="#ccfbf1", ha="center", va="center", fontsize=7.0 if compact else 7.8, fontweight="bold", zorder=8)

    # Optical centerline
    ax.plot([0, 0], [130.4, 397.0], color="#f8fafc", lw=0.6, ls=":", alpha=0.55, zorder=8)


def plot_hero_cross_section(spec: dict, data: dict) -> None:
    """Render high-DPI primary 2D cross-section vacuum pressure map with reference colorbar + axial profile."""
    sp = data["spatial_tpmc"]
    gm = sp["grid_meta"]
    x_edges = np.linspace(gm["x_min"], gm["x_max"], gm["nx"] + 1)
    z_edges = np.linspace(gm["z_min"], gm["z_max"], gm["nz"] + 1)

    P_amb = np.array([[np.nan if v is None else v for v in row] for row in sp["P_map_ambient_torr"]], dtype=np.float64)
    c_amb = data["cases"]["ambient_esd_on"]
    c_grd = data["cases"]["guard_vac_esd_on"]
    c_met = data["cases"]["metal_ref_esd_on"]

    fig = plt.figure(figsize=(16.2, 11.2), dpi=300, facecolor="#0b1120")
    gs = GridSpec(1, 3, width_ratios=[1.82, 0.11, 0.72], wspace=0.28, left=0.055, right=0.96, top=0.895, bottom=0.07)

    ax = fig.add_subplot(gs[0, 0], facecolor="#0f172a")
    cax = fig.add_subplot(gs[0, 1])
    ax_p = fig.add_subplot(gs[0, 2], facecolor="#0f172a")

    vmin, vmax = 3.0e-11, 1.0e-8
    norm = LogNorm(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("#0f172a", alpha=0.0)

    mesh = ax.pcolormesh(x_edges, z_edges, P_amb, cmap=cmap, norm=norm, shading="flat", zorder=2)
    draw_gun_cad_overlay(ax, show_labels=True, compact=False)

    # Callout annotations cleanly placed outside chamber body (zero wall overlap!)
    box_kw = dict(boxstyle="round,pad=0.35", fc="#0f172a", ec="#38bdf8", lw=1.0, alpha=0.94)
    box_warn = dict(boxstyle="round,pad=0.35", fc="#1c1917", ec="#f43f5e", lw=1.1, alpha=0.95)
    arrow_kw = dict(arrowstyle="->", color="#e2e8f0", lw=1.1, connectionstyle="arc3,rad=0.08")
    arrow_hot = dict(arrowstyle="->", color="#fb7185", lw=1.3, connectionstyle="arc3,rad=-0.10")

    ax.annotate(
        f"發射區 Tip / Extractor\nP = {c_amb['P_tip_torr']:.2e} Torr\n(ESD ON, DENKA <2e-9 PASS 12.3x)",
        xy=(6.0, 131.5), xytext=(-195.0, 78.0),
        color="#bae6fd", fontsize=8.3, fontweight="bold", bbox=box_kw, arrowprops=arrow_kw, zorder=10,
    )
    ax.annotate(
        f"上腔主空間 (CF100 全金屬)\nP = {c_amb['P_upper_torr']:.2e} Torr\n" + r"$S_{\mathrm{eff}}(\mathrm{N_2})$" + f"={c_amb['S_up_eff_Ls']['N2']:.2f} L/s",
        xy=(-48.0, 165.0), xytext=(-195.0, 178.0),
        color="#e0f2fe", fontsize=8.2, bbox=box_kw, arrowprops=arrow_kw, zorder=10,
    )
    ax.annotate(
        f"中段壓差光圈 Ø0.80×1.0 mm\n壓差隔離比 = {c_amb['isolation_ratio_lower_to_tip']:.1f}×\n(建議加裝無氧銅壓潰墊圈)",
        xy=(6.0, 254.2), xytext=(86.0, 236.0),
        color="#fef08a", fontsize=8.1, bbox=dict(boxstyle="round,pad=0.35", fc="#1e1b0f", ec="#eab308", lw=1.0, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#fde047", lw=1.1), zorder=10,
    )
    ax.annotate(
        f"下腔主空間 (1 atm 外氣滲透穩態)\nP = {c_amb['P_lower_torr']:.2e} Torr (" + r"$\mathrm{H_2O}$" + "佔86%)\n" + r"$S_{\mathrm{eff}}(\mathrm{H_2O})$" + f"={c_amb['S_lo_eff_Ls']['H2O']:.2f} L/s",
        xy=(38.0, 332.0), xytext=(86.0, 316.0),
        color="#fed7aa", fontsize=8.1, bbox=dict(boxstyle="round,pad=0.35", fc="#1f1610", ec="#fb923c", lw=1.0, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#fdba74", lw=1.1), zorder=10,
    )
    ax.annotate(
        f"最下端 Ø16.0 mm 開孔密封\nAS568-117 Viton 75 (ID 20.29 / CSD 2.62)\n局域峰值 P = {c_amb['P_bottom_bore_torr']:.2e} Torr\n(溝槽 ID20.1×W3.55×H1.95, 壓縮 25.6%)",
        xy=(11.5, 396.0), xytext=(46.0, 412.0),
        color="#fecdd3", fontsize=7.9, fontweight="bold", bbox=box_warn, arrowprops=arrow_hot, zorder=10,
    )
    ax.text(-194.0, 12.0, "上/下法蘭: 6\" CF100\nOFHC 無氧銅全金屬密封\n(OD 152.4 × H 397 mm)",
            color="#fdba74", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.3", fc="#171e2e", ec="#ea580c", lw=0.8, alpha=0.92), zorder=10)

    ax.set_xlim(-204, 215)
    ax.set_ylim(452, -42)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("徑向 / 側口展開座標 x (mm)", color="#e2e8f0", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("軸向座標 z (mm)  [z=0 上蓋頂面 → z=397 底法蘭 Viton 75]", color="#e2e8f0", fontsize=10.5, fontweight="bold")
    ax.tick_params(colors="#cbd5e1", labelsize=9)
    for spn in ax.spines.values():
        spn.set_color("#334155")
    ax.grid(color="#334155", alpha=0.22, ls=":")
    ax.set_title("2D 真空模擬剖面圖 (3D TPMC 分子流空間場 — 1 atm 大氣外壓穩態, Day 30)", color="#f8fafc", fontsize=11.3, fontweight="bold", pad=10)

    # --- Prominent Dual-Scale Reference Colorbar (Torr cleanly on LEFT, mbar cleanly on RIGHT!) ---
    cbar = fig.colorbar(mesh, cax=cax, extend="both")
    ticks_torr = [3e-11, 5e-11, 1e-10, 2e-10, 5e-10, 1e-9, 2e-9, 5e-9, 1e-8]
    cbar.set_ticks(ticks_torr)
    cbar.set_ticklabels([
        r"$3\times 10^{-11}$", r"$5\times 10^{-11}$", r"$1\times 10^{-10}$", r"$2\times 10^{-10}$",
        r"$5\times 10^{-10}$", r"$1\times 10^{-9}$", r"$2\times 10^{-9}$", r"$5\times 10^{-9}$", r"$1\times 10^{-8}$"
    ])
    cax.yaxis.set_ticks_position("left")
    cax.yaxis.set_label_position("left")
    cbar.set_label("參考色 Bar — 壓強 P (Torr)", color="#f8fafc", fontsize=10.2, fontweight="bold", labelpad=8)
    cbar.ax.tick_params(colors="#f8fafc", labelsize=8.5)
    cbar.outline.set_edgecolor("#475569")

    ref_lines = [
        (c_amb["P_tip_torr"], "Tip", "#e0f2fe"),
        (c_amb["P_lower_torr"], "下腔", "#fef08a"),
        (2.0e-9, "DENKA上限", "#ffffff"),
        (c_amb["P_bottom_bore_torr"], "O-ring", "#fecdd3"),
    ]
    for pval, lbl, col in ref_lines:
        cbar.ax.axhline(pval, color=col, lw=1.6, ls="-" if "上限" not in lbl else "--")

    cax_mbar = cbar.ax.twinx()
    cax_mbar.set_yscale("log")
    cax_mbar.set_ylim(vmin * 1.33322, vmax * 1.33322)
    mbar_ticks = [5e-11, 1e-10, 5e-10, 1e-9, 5e-9, 1e-8]
    cax_mbar.set_yticks(mbar_ticks)
    cax_mbar.set_yticklabels([r"$5\times 10^{-11}$", r"$1\times 10^{-10}$", r"$5\times 10^{-10}$", r"$1\times 10^{-9}$", r"$5\times 10^{-9}$", r"$1\times 10^{-8}$"])
    cax_mbar.set_ylabel("等效壓強 (mbar)", color="#94a3b8", fontsize=9.2, labelpad=6)
    cax_mbar.tick_params(colors="#94a3b8", labelsize=7.8)
    for spn in cax_mbar.spines.values():
        spn.set_color("#475569")

    # --- Right Panel: Axial Centerline Profile P(r=0, z) aligned 1:1 with z-axis! ---
    z_ax = np.array(sp["axial_profile"]["z_mm"])
    p_ax_amb = np.array([np.nan if v is None else v for v in sp["axial_profile"]["P_ambient_torr"]], dtype=np.float64)
    p_ax_grd = np.array([np.nan if v is None else v for v in sp["axial_profile"]["P_guard_torr"]], dtype=np.float64)

    ax_p.semilogx(p_ax_amb, z_ax, color="#f43f5e", lw=2.3, label=f"1 atm 大氣外壓 + Viton 75\n(Tip {c_amb['P_tip_torr']:.2e} / 下腔 {c_amb['P_lower_torr']:.2e})")
    ax_p.semilogx(p_ax_grd, z_ax, color="#38bdf8", lw=2.0, ls="--", label=f"保護真空 1e-7 + Viton 75\n(Tip {c_grd['P_tip_torr']:.2e} / 下腔 {c_grd['P_lower_torr']:.2e})")
    ax_p.axvline(2.0e-9, color="#fbbf24", lw=1.2, ls="-.", label=r"DENKA 174C 上限 ($2.0\times 10^{-9}$)")
    ax_p.axvline(5.0e-10, color="#34d399", lw=1.0, ls=":", label=r"理想發射區目標 ($5.0\times 10^{-10}$)")

    ax_p.axhspan(111.5, 134.5, color="#ec4899", alpha=0.14)
    ax_p.text(4.0e-11, 124.0, "Tip/Extractor\nESD 區", color="#f9a8d4", fontsize=7.6, va="center")
    ax_p.axhline(254.2, color="#facc15", lw=1.0, ls="--", alpha=0.8)
    ax_p.text(2.4e-10, 248.0, "Ø0.80 壓差光圈 (z=254.2)", color="#fef08a", fontsize=7.6)
    ax_p.axhspan(377.2, 397.0, color="#f43f5e", alpha=0.18)
    ax_p.text(4.0e-11, 387.0, "Ø16底孔\nViton 75", color="#fda4af", fontsize=7.6, va="center")

    ax_p.set_xlim(3.5e-11, 1.2e-8)
    ax_p.set_ylim(452, -42)
    ax_p.xaxis.set_major_formatter(LOG_FMT)
    ax_p.set_xlabel("軸線真空壓強 P(r=0, z) (Torr)", color="#e2e8f0", fontsize=10.2, fontweight="bold")
    ax_p.set_title("軸線壓強分佈對照 (從 E-7 疊代收斂)", color="#f8fafc", fontsize=10.8, fontweight="bold", pad=10)
    ax_p.tick_params(colors="#cbd5e1", labelsize=8.8, labelleft=False)
    ax_p.grid(True, which="both", color="#334155", alpha=0.35, ls=":")
    for spn in ax_p.spines.values():
        spn.set_color("#334155")
    ax_p.legend(loc="upper right", fontsize=7.5, facecolor="#1e293b", edgecolor="#475569", labelcolor="#f1f5f9")

    fig.suptitle(
        "Schottky 30kV CF100 Gun (v2.1) — 最終真空模擬剖面圖與參考色 Bar\n"
        "上腔 Agilent Diode 25 L/s ｜ 下腔 Agilent StarCell 20 L/s ｜ 底孔 Ø16 mm AS568-117 Viton 75 密封 ｜ 150°C×5d 烘烤 + 180 µA ESD",
        color="#f8fafc", fontsize=13.2, fontweight="bold", y=0.975,
    )
    fig.savefig(OUT_HERO_PNG, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"SAVED: {OUT_HERO_PNG}")


def plot_iteration_and_comparison(spec: dict, data: dict) -> None:
    """Render 4-panel figure: Ambient vs Guard cross-sections, E-7 iteration, 0-30d transient, and 6-species breakdown."""
    sp = data["spatial_tpmc"]
    gm = sp["grid_meta"]
    x_edges = np.linspace(gm["x_min"], gm["x_max"], gm["nx"] + 1)
    z_edges = np.linspace(gm["z_min"], gm["z_max"], gm["nz"] + 1)
    P_amb = np.array([[np.nan if v is None else v for v in row] for row in sp["P_map_ambient_torr"]], dtype=np.float64)
    P_grd = np.array([[np.nan if v is None else v for v in row] for row in sp["P_map_guard_torr"]], dtype=np.float64)

    c_amb = data["cases"]["ambient_esd_on"]
    c_grd = data["cases"]["guard_vac_esd_on"]
    tr_iter = c_amb["iteration_trace"]
    trans = data["transient_from_E7"]

    fig = plt.figure(figsize=(16.5, 11.0), dpi=300, facecolor="#0b1120")
    gs = GridSpec(2, 3, width_ratios=[1.0, 1.0, 1.25], height_ratios=[1.08, 1.0], wspace=0.26, hspace=0.30, left=0.05, right=0.95, top=0.90, bottom=0.07)

    vmin, vmax = 3.0e-11, 1.0e-8
    norm = LogNorm(vmin=vmin, vmax=vmax)
    cmap = plt.get_cmap("turbo").copy()
    cmap.set_bad("#0f172a", alpha=0.0)

    # Panel A1: Ambient 1 atm outside Viton 75
    ax1 = fig.add_subplot(gs[0, 0], facecolor="#0f172a")
    m1 = ax1.pcolormesh(x_edges, z_edges, P_amb, cmap=cmap, norm=norm, shading="flat", zorder=2)
    draw_gun_cad_overlay(ax1, show_labels=False, compact=True)
    ax1.set_xlim(-148, 148)
    ax1.set_ylim(415, -36)
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_title(f"(A) 底部 Viton 75 外側面對 1 atm 大氣 (22°C, 50% RH)\nTip {c_amb['P_tip_torr']:.2e} ｜ 下腔 {c_amb['P_lower_torr']:.2e} ｜ 底孔 {c_amb['P_bottom_bore_torr']:.2e} Torr",
                  color="#fecdd3", fontsize=9.0, fontweight="bold")
    ax1.tick_params(colors="#cbd5e1", labelsize=8)
    ax1.set_xlabel("x (mm)", color="#cbd5e1", fontsize=8.5)
    ax1.set_ylabel("z (mm)", color="#cbd5e1", fontsize=8.5)
    for s in ax1.spines.values():
        s.set_color("#334155")

    # Panel A2: Guard Vacuum 1e-7 Torr outside Viton 75
    ax2 = fig.add_subplot(gs[0, 1], facecolor="#0f172a")
    ax2.pcolormesh(x_edges, z_edges, P_grd, cmap=cmap, norm=norm, shading="flat", zorder=2)
    draw_gun_cad_overlay(ax2, show_labels=False, compact=True)
    ax2.set_xlim(-148, 148)
    ax2.set_ylim(415, -36)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_title("(B) 底部 Viton 75 外側接保護真空 (" + r"$1\times 10^{-7}$" + " Torr)\n" +
                  f"Tip {c_grd['P_tip_torr']:.2e} ｜ 下腔 {c_grd['P_lower_torr']:.2e} ｜ 底孔 {c_grd['P_bottom_bore_torr']:.2e} Torr",
                  color="#bae6fd", fontsize=9.0, fontweight="bold")
    ax2.tick_params(colors="#cbd5e1", labelsize=8)
    ax2.set_xlabel("x (mm)", color="#cbd5e1", fontsize=8.5)
    for s in ax2.spines.values():
        s.set_color("#334155")
    cb = fig.colorbar(m1, ax=[ax1, ax2], fraction=0.032, pad=0.02, extend="both")
    cb.ax.yaxis.set_major_formatter(LOG_FMT)
    cb.set_label("壓強 P (Torr)", color="#f8fafc", fontsize=8.8, fontweight="bold")
    cb.ax.tick_params(colors="#f8fafc", labelsize=8)

    # Panel C: E-7 Nonlinear Fixed-Point Iteration (Pressure & Pumping Speed)
    ax3 = fig.add_subplot(gs[0, 2], facecolor="#0f172a")
    k_pts = [0] + [r["iter"] + 1 for r in tr_iter[:12]]
    p_tip_k = [1.0e-7] + [r["P_tip_torr"] for r in tr_iter[:12]]
    p_lo_k = [1.0e-7] + [r["P_lower_torr"] for r in tr_iter[:12]]
    p_bore_k = [1.0e-7] + [r["P_bottom_bore_torr"] for r in tr_iter[:12]]
    s_up_k = [tr_iter[0]["S_up_eff_N2_Ls"]] + [r["S_up_eff_N2_Ls"] for r in tr_iter[:12]]
    s_lo_k = [tr_iter[0]["S_lo_eff_N2_Ls"]] + [r["S_lo_eff_N2_Ls"] for r in tr_iter[:12]]

    l1, = ax3.semilogy(k_pts, p_tip_k, "o-", color="#38bdf8", lw=2.0, ms=4.5, label="P_tip (上腔發射區)")
    l2, = ax3.semilogy(k_pts, p_lo_k, "s-", color="#fb923c", lw=2.0, ms=4.5, label="P_lower (下腔)")
    l3, = ax3.semilogy(k_pts, p_bore_k, "^-", color="#f43f5e", lw=1.8, ms=4.5, label="P_bore (底孔 Viton 75)")
    ax3.set_xlabel("疊代次數 k（自 " + r"$P^{(0)} = 1.0\times 10^{-7}$" + " Torr 起算）", color="#e2e8f0", fontsize=9.2, fontweight="bold")
    ax3.set_ylabel("腔體壓強 P (Torr)", color="#38bdf8", fontsize=9.2, fontweight="bold")
    ax3.set_ylim(5e-11, 2e-7)
    ax3.yaxis.set_major_formatter(LOG_FMT)
    ax3.tick_params(colors="#cbd5e1", labelsize=8.5)
    ax3.grid(True, which="both", color="#334155", alpha=0.35, ls=":")

    ax3r = ax3.twinx()
    l4, = ax3r.plot(k_pts, s_up_k, "d--", color="#34d399", lw=1.8, ms=4.2, label=r"上腔 25L Diode $S_{\mathrm{eff}}(\mathrm{N_2})$")
    l5, = ax3r.plot(k_pts, s_lo_k, "v--", color="#c084fc", lw=1.8, ms=4.2, label=r"下腔 20L StarCell $S_{\mathrm{eff}}(\mathrm{N_2})$")
    ax3r.set_ylabel("有效抽速 " + r"$S_{\mathrm{eff}}(\mathrm{N_2})$" + " (L/s)", color="#34d399", fontsize=9.2, fontweight="bold")
    ax3r.set_ylim(10.0, 21.5)
    ax3r.tick_params(colors="#a7f3d0", labelsize=8.5)
    ax3.set_title("(C) 從 " + r"$10^{-7}$" + " Torr 耦合疊代收斂曲線（壓強 vs 離子幫浦抽速）", color="#f8fafc", fontsize=9.5, fontweight="bold")
    lines = [l1, l2, l3, l4, l5]
    ax3.legend(lines, [ln.get_label() for ln in lines], loc="upper right", fontsize=7.5, facecolor="#1e293b", edgecolor="#475569", labelcolor="#f1f5f9")
    for s in list(ax3.spines.values()) + list(ax3r.spines.values()):
        s.set_color("#334155")

    # Panel D: Time-Domain Pumpdown & 0-30 Day Fickian Permeation Transient from 1e-7 Torr
    ax4 = fig.add_subplot(gs[1, 0:2], facecolor="#0f172a")
    t_s = np.array([max(r["t_sec"], 0.005) for r in trans])
    ax4.loglog(t_s, [r["P_tip_torr"] for r in trans], color="#38bdf8", lw=2.2, label="P_tip (發射區)")
    ax4.loglog(t_s, [r["P_lower_torr"] for r in trans], color="#fb923c", lw=2.2, label="P_lower (下腔 20L StarCell)")
    ax4.loglog(t_s, [r["P_bottom_bore_torr"] for r in trans], color="#f43f5e", lw=2.0, ls="--", label="P_bore (Ø16 底孔 Viton 75)")
    ax4.axhline(2.0e-9, color="#fbbf24", lw=1.1, ls="-.", label=r"DENKA 174C 上限 ($2.0\times 10^{-9}$ Torr)")
    for ts_m, lbl_m in [(1.0, "1 s"), (60.0, "1 min"), (3600.0, "1 hr"), (86400.0, "1 day"), (7 * 86400.0, "7 days"), (30 * 86400.0, "30 days")]:
        ax4.axvline(ts_m, color="#475569", lw=0.8, ls=":")
        ax4.text(ts_m * 1.08, 1.35e-7, lbl_m, color="#94a3b8", fontsize=7.8, va="top")
    ax4.text(2.5, 1.8e-8, "Phase 1: 容積快速抽氣\n(" + r"$10^{-7}\rightarrow 10^{-10}$" + " Torr, ~5 s)", color="#bae6fd", fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.3", fc="#172554", ec="#38bdf8", lw=0.8))
    ax4.text(4.5e4, 4.2e-10, "Phase 3: Viton 75 " + r"$\mathrm{H_2O}$" + "\nFickian 滲透突破 (Day 1–20)", color="#fecdd3", fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.3", fc="#3b0712", ec="#f43f5e", lw=0.8))
    ax4.set_xlim(0.008, 3.8e6)
    ax4.set_ylim(5e-11, 2e-7)
    ax4.xaxis.set_major_formatter(LOG_FMT)
    ax4.yaxis.set_major_formatter(LOG_FMT)
    ax4.set_xlabel("時間 t (秒，對數刻度 — 涵蓋 0.01 秒至 30 天穩態)", color="#e2e8f0", fontsize=9.2, fontweight="bold")
    ax4.set_ylabel("真空壓強 P(t) (Torr)", color="#e2e8f0", fontsize=9.2, fontweight="bold")
    ax4.set_title("(D) 從 " + r"$10^{-7}$" + " Torr 啟動離子幫浦至 30 天 Viton 75 大氣滲透瞬態演化", color="#f8fafc", fontsize=9.6, fontweight="bold")
    ax4.tick_params(colors="#cbd5e1", labelsize=8.5)
    ax4.grid(True, which="both", color="#334155", alpha=0.35, ls=":")
    ax4.legend(loc="lower left", fontsize=8.0, facecolor="#1e293b", edgecolor="#475569", labelcolor="#f1f5f9")
    for s in ax4.spines.values():
        s.set_color("#334155")

    # Panel E: 6-Species Partial Pressure Stacked Bar (Ambient 1 atm, ESD ON)
    ax5 = fig.add_subplot(gs[1, 2], facecolor="#0f172a")
    nodes_lbl = ["發射區\nTip", "上腔\nPlenum", "下腔\nLower", "底孔\nViton 75"]
    sp_dicts = [c_amb["species_tip_torr"], c_amb["species_upper_torr"], c_amb["species_lower_torr"], c_amb["species_bottom_bore_torr"]]
    sp_colors = {"H2": "#38bdf8", "H2O": "#f43f5e", "N2": "#fbbf24", "O2": "#34d399", "Ar": "#a855f7", "He": "#94a3b8"}
    x_pos = np.arange(len(nodes_lbl))
    width = 0.13
    for i, sp_name in enumerate(["H2", "H2O", "N2", "O2", "Ar", "He"]):
        vals = [d[sp_name] for d in sp_dicts]
        ax5.bar(x_pos + (i - 2.5) * width, vals, width=width, color=sp_colors[sp_name], label=sp_name, zorder=3)
    ax5.set_yscale("log")
    ax5.set_ylim(1e-13, 1e-8)
    ax5.yaxis.set_major_formatter(LOG_FMT)
    ax5.set_xticks(x_pos)
    ax5.set_xticklabels(nodes_lbl, color="#f1f5f9", fontsize=8.8, fontweight="bold")
    ax5.set_ylabel("殘餘氣體分壓 P_i (Torr)", color="#e2e8f0", fontsize=9.2, fontweight="bold")
    ax5.set_title("(E) 6 種殘餘氣體穩態分壓結構 (1 atm 大氣外壓)", color="#f8fafc", fontsize=9.8, fontweight="bold")
    ax5.tick_params(colors="#cbd5e1", labelsize=8.5)
    ax5.grid(True, which="both", axis="y", color="#334155", alpha=0.35, ls=":")
    ax5.legend(ncol=3, loc="upper left", fontsize=7.8, facecolor="#1e293b", edgecolor="#475569", labelcolor="#f1f5f9")
    for s in ax5.spines.values():
        s.set_color("#334155")

    fig.suptitle(
        "Schottky 30kV CF100 Gun (v2.1) — E-7 疊代收斂、30 天滲透瞬態與外氣/保護真空對照分析",
        color="#f8fafc", fontsize=13.0, fontweight="bold", y=0.968,
    )
    fig.savefig(OUT_COMP_PNG, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"SAVED: {OUT_COMP_PNG}")


def build_interactive_html(spec: dict, data: dict) -> None:
    """Build standalone zero-dependency interactive HTML with live JS E-7 iterative solver & 2D vacuum cross-section."""
    payload = {"spec": spec, "data": data}
    payload_json = json.dumps(payload, separators=(",", ":"))

    html = f"""<!DOCTYPE html>
<html lang="zh-Hant">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Schottky 30kV CF100 Gun v2.1 — 腔體密封確認、E-7 疊代與真空模擬剖面圖</title>
<style>
  :root {{
    --bg:#0b1120; --panel:#11192e; --panel2:#18233e; --border:#27385c;
    --text:#e6eefc; --muted:#94a3b8; --accent:#38bdf8; --ok:#34d399; --warn:#fbbf24; --hot:#f43f5e;
  }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:'Segoe UI','Microsoft JhengHei',sans-serif; background:var(--bg); color:var(--text); line-height:1.5; }}
  header {{ background:linear-gradient(135deg,#0f172a,#1e293b); border-bottom:1px solid var(--border); padding:16px 26px; }}
  header h1 {{ margin:0 0 4px; font-size:1.38rem; }}
  header .sub {{ color:var(--muted); font-size:0.88rem; }}
  main {{ max-width:1440px; margin:0 auto; padding:18px 24px 36px; }}
  .grid-2 {{ display:grid; grid-template-columns:1.25fr 1fr; gap:16px; }}
  .grid-4 {{ display:grid; grid-template-columns:repeat(4,1fr); gap:12px; margin-bottom:14px; }}
  @media(max-width:1024px) {{ .grid-2,.grid-4 {{ grid-template-columns:1fr; }} }}
  .card {{ background:var(--panel); border:1px solid var(--border); border-radius:10px; padding:15px 17px; margin-bottom:16px; }}
  .card h2 {{ margin:0 0 10px; font-size:1.02rem; color:#bae6fd; border-bottom:1px solid var(--border); padding-bottom:7px; }}
  .kpi {{ background:var(--panel2); border:1px solid var(--border); border-radius:8px; padding:11px 13px; }}
  .kpi .lbl {{ font-size:0.78rem; color:var(--muted); }}
  .kpi .val {{ font-size:1.26rem; font-weight:700; margin:3px 0; }}
  .kpi .val.ok {{ color:var(--ok); }}
  .kpi .val.warn {{ color:var(--warn); }}
  .kpi .val.hot {{ color:var(--hot); }}
  .ctrl {{ margin-bottom:10px; }}
  .ctrl label {{ display:flex; justify-content:space-between; font-size:0.84rem; color:#cbd5e1; margin-bottom:3px; }}
  .ctrl select, .ctrl input[type=range] {{ width:100%; }}
  .ctrl select {{ padding:6px 9px; background:var(--panel2); color:var(--text); border:1px solid var(--border); border-radius:6px; }}
  canvas {{ width:100%; background:#070c18; border:1px solid var(--border); border-radius:8px; display:block; }}
  table {{ width:100%; border-collapse:collapse; font-size:0.82rem; }}
  th,td {{ padding:6px 8px; border-bottom:1px solid var(--border); text-align:left; }}
  th {{ background:var(--panel2); color:#93c5fd; }}
  .pill {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.74rem; font-weight:700; }}
  .pill.ok {{ background:#064e3b; color:#6ee7b7; }}
  .pill.warn {{ background:#78350f; color:#fde68a; }}
  .pill.hot {{ background:#7f1d1d; color:#fecaca; }}
  #probeReadout {{ font-size:0.84rem; color:#bae6fd; margin-top:6px; min-height:22px; }}
</style>
</head>
<body>
<header>
  <h1>Schottky 30kV CF100 Gun (v2.1) — 腔體密封確認、E-7 耦合疊代與 2D 真空模擬剖面儀表板</h1>
  <div class="sub">上腔 Agilent VacIon Plus 25 L/s Diode ｜ 下腔 Agilent VacIon Plus 20 L/s StarCell ｜ 底孔 Ø16.0 mm AS568-117 Viton 75 O-ring ｜ 6 氣體耦合矩陣 + 3D TPMC (850k 射線驗證)</div>
</header>
<main>
  <div class="grid-4" id="kpiRow"></div>

  <div class="grid-2">
    <div class="card">
      <h2>互動式 2D 真空模擬剖面圖與參考色 Bar（滑鼠移入量測任意點壓強 P(x, z)）</h2>
      <canvas id="profileCanvas" width="760" height="620"></canvas>
      <div id="probeReadout">移動滑鼠至剖面圖腔體內，即可即時讀取 3D TPMC 空間壓強 P(x, z) [Torr / mbar]。</div>
    </div>
    <div>
      <div class="card">
        <h2>即時參數控制（瀏覽器端 4 節點 × 6 氣體 E-7 疊代引擎）</h2>
        <div class="ctrl">
          <label><span>底部 Ø16 mm AS568-117 Viton 75 外側邊界環境</span></label>
          <select id="selEnv" onchange="recompute()">
            <option value="ambient_1atm" selected>1 atm 大氣外壓 (22°C, 50% RH — 穩態滲透)</option>
            <option value="guard_vacuum">保護真空 Guard Vacuum (1×10⁻⁷ Torr — 零大氣滲透)</option>
          </select>
        </div>
        <div class="ctrl">
          <label><span>底部 Ø16 mm 密封件選型對照</span></label>
          <select id="selSeal" onchange="recompute()">
            <option value="viton75" selected>AS568-117 Viton 75 Duro (FKM) O-ring</option>
            <option value="metal">全金屬 CF16 無氧銅對照組 (零彈性體)</option>
          </select>
        </div>
        <div class="ctrl">
          <label><span>發射源狀態 (180 µA Mo Extractor ESD)</span></label>
          <select id="selEsd" onchange="recompute()">
            <option value="on" selected>發射運轉中 (180 µA ESD = 1.03×10⁻⁹ Torr·L/s)</option>
            <option value="off">待機不發射 (ESD OFF)</option>
          </select>
        </div>
        <div class="ctrl">
          <label><span>中段 CL 壓差光圈孔徑 D_ap</span><strong id="lblAp">0.80 mm</strong></label>
          <input type="range" id="slAp" min="0.30" max="2.00" step="0.05" value="0.80" oninput="recompute()" />
        </div>
        <div class="ctrl">
          <label><span>環境相對濕度 RH（僅大氣外壓工況生效）</span><strong id="lblRh">50 %</strong></label>
          <input type="range" id="slRh" min="0" max="95" step="5" value="50" oninput="recompute()" />
        </div>
        <div id="pumpSpeedBox" style="font-size:0.83rem;color:#cbd5e1;background:var(--panel2);border:1px solid var(--border);border-radius:8px;padding:10px 12px;"></div>
      </div>

      <div class="card">
        <h2>從 1.0×10⁻⁷ Torr 耦合疊代收斂紀錄（壓強 ↔ 抽速）</h2>
        <div style="max-height:240px;overflow-y:auto;"><table id="iterTable"></table></div>
      </div>
    </div>
  </div>

  <div class="card">
    <h2>最後一版 (v2.1) 腔體 12 處密封點全面確認總表</h2>
    <table id="sealTable"></table>
  </div>
</main>

<script>
const PAYLOAD = {payload_json};
const SPEC = PAYLOAD.spec;
const DATA = PAYLOAD.data;
const SPECIES = ["H2","H2O","N2","O2","Ar","He"];
const MOLAR_MASS = {{H2:2.016,H2O:18.015,N2:28.014,O2:31.999,Ar:39.948,He:4.0026}};
const R_GAS = 8.314462618, E_Q = 1.602176634e-19, MOL_PER_TORR_L = 3.271e19;

function thermalSpeed(sp, T=295.15) {{
  return Math.sqrt(8.0 * R_GAS * T / (Math.PI * MOLAR_MASS[sp] * 1e-3));
}}
function clausingTube(L, D) {{
  if (L <= 0) return 1.0;
  const x = L / D;
  if (x < 1e-4) return 1.0 / (1.0 + 0.5 * x);
  const lr = 2.0 * x, s = Math.sqrt(lr*lr + 4.0);
  const num = Math.pow((8.0 - lr*lr)*s + Math.pow(lr,3) - 16.0, 2);
  const den = 72.0*lr*s - 288.0*Math.log(0.5*lr + 0.5*s);
  return 1.0 + 0.25*lr*lr - 0.25*lr*s - num/den;
}}
function orifCond(sp, area_mm2, T=295.15) {{
  return 0.25 * thermalSpeed(sp, T) * (area_mm2 * 1e-6) * 1000.0;
}}
function tubeCond(sp, D, L, T=295.15) {{
  return orifCond(sp, 0.25*Math.PI*D*D, T) * clausingTube(L, D);
}}
function ionRolloff(P, pRef=1e-8, fMin=0.50, decay=0.42) {{
  if (P >= pRef) return 1.0;
  const dec = Math.log10(pRef / Math.max(P, 1e-14));
  return fMin + (1.0 - fMin) * Math.exp(-decay * dec);
}}
function solve4x4(A, b) {{
  const M = A.map((r,i) => r.slice().concat([b[i]]));
  for (let i=0;i<4;i++) {{
    let piv = i;
    for (let r=i+1;r<4;r++) if (Math.abs(M[r][i]) > Math.abs(M[piv][i])) piv = r;
    const tmp = M[i]; M[i] = M[piv]; M[piv] = tmp;
    const div = M[i][i];
    for (let c=i;c<5;c++) M[i][c] /= div;
    for (let r=0;r<4;r++) if (r !== i) {{
      const f = M[r][i];
      for (let c=i;c<5;c++) M[r][c] -= f * M[i][c];
    }}
  }}
  return [M[0][4], M[1][4], M[2][4], M[3][4]];
}}

function solve4NodeJS(bottomEnv, bottomSeal, esdOn, apDmm, rhPct) {{
  const tC = SPEC.ambient.temperature_C, tK = tC + 273.15;
  const g = SPEC.geometry_v21_mm, b = SPEC.bakeout_and_outgassing, orCfg = SPEC.bottom_oring_viton75;
  const dIdCm = orCfg.id_in * 2.54, dCsCm = orCfg.csd_in * 2.54;
  const circumCm = Math.PI * (dIdCm + dCsCm);
  const aOrVac = bottomSeal === "metal" ? 0.0 : (Math.PI * circumCm * dCsCm) * orCfg.exposed_vacuum_fraction;
  const gPermCm = orCfg.compression_shape_factor_G_over_L * circumCm;
  const stpToTorrL = 0.760 * (tK / 273.15);
  const pH2oSat = Math.pow(10.0, 8.07131 - 1730.63 / (233.426 + tC));
  const pH2oExt = (rhPct / 100.0) * pH2oSat;
  const pAtm = SPEC.ambient.pressure_torr, pDry = Math.max(0.0, pAtm - pH2oExt);
  const df = SPEC.ambient.dry_air_mole_fractions;
  const pExtAmb = {{H2O:pH2oExt, N2:pDry*df.N2, O2:pDry*df.O2, Ar:pDry*df.Ar, He:pAtm*df.He, H2:pAtm*df.H2}};
  const qEsdTot = esdOn ? (b.extractor_esd.bombardment_current_uA * 1e-6 / E_Q) * b.extractor_esd.esd_yield_mol_per_e / MOL_PER_TORR_L : 0.0;

  const Q = {{}}, C01 = {{}}, C12 = {{}}, C23 = {{}}, CpUp = {{}}, CpLo = {{}};
  for (const sp of SPECIES) {{
    const q0 = g.upper_chamber.tip_cavity_area_cm2 * b.ss316l_ep_outgassing_torr_L_s_cm2 * b.ss316l_species_fractions[sp] + qEsdTot * b.extractor_esd.species_fractions[sp];
    const q1 = g.upper_chamber.plenum_and_ga_area_cm2 * b.ss316l_ep_outgassing_torr_L_s_cm2 * b.ss316l_species_fractions[sp];
    const q2 = g.lower_chamber.effective_area_cm2 * b.ss316l_ep_outgassing_torr_L_s_cm2 * b.ss316l_species_fractions[sp];
    const q3ss = g.bottom_flange_bore.wall_area_cm2 * b.ss316l_ep_outgassing_torr_L_s_cm2 * b.ss316l_species_fractions[sp];
    const q3vo = aOrVac * b.viton75_baked_outgassing_torr_L_s_cm2 * b.viton75_species_fractions[sp];
    let q3p = 0.0;
    if (bottomSeal !== "metal") {{
      const kp = SPEC.viton_permeation_22C.Kp[sp];
      const pOut = bottomEnv === "ambient_1atm" ? pExtAmb[sp] : (SPEC.guard_vacuum_default.pressure_torr * SPEC.guard_vacuum_default.species_fractions[sp]);
      q3p = kp * gPermCm * (pOut / 760.0) * stpToTorrL;
    }}
    Q[sp] = [q0, q1, q2, q3ss + q3vo + q3p];
    C01[sp] = orifCond(sp, g.louver_shield.open_slot_area_mm2, tK) * g.louver_shield.molecular_W_tpmc;
    const cap = tubeCond(sp, apDmm, g.cl_liner_and_aperture.aperture_thickness_mm, tK);
    const clin = tubeCond(sp, g.cl_liner_and_aperture.liner_id_mm, g.cl_liner_and_aperture.length_mm, tK);
    C12[sp] = 1.0 / (1.0/cap + 1.0/clin);
    C23[sp] = tubeCond(sp, g.bottom_flange_bore.bore_d_mm, g.bottom_flange_bore.bore_length_mm, tK);
    CpUp[sp] = tubeCond(sp, g.upper_pump_port.id_mm, g.upper_pump_port.cad_neck_length_mm, tK);
    CpLo[sp] = tubeCond(sp, g.lower_pump_port.id_mm, g.lower_pump_port.cad_neck_length_mm, tK);
  }}

  const upCfg = SPEC.pumps.upper_diode_25, loCfg = SPEC.pumps.lower_starcell_20;
  let Pest = [1e-7, 1e-7, 1e-7, 1e-7];
  const trace = [];
  let S_up_eff = {{}}, S_lo_eff = {{}};
  for (let it=0; it<60; it++) {{
    const fUp = ionRolloff(Pest[1], upCfg.uhv_rolloff_ref_torr, upCfg.uhv_rolloff_min_factor, upCfg.uhv_rolloff_decay);
    const fLo = ionRolloff(Pest[2], loCfg.uhv_rolloff_ref_torr, loCfg.uhv_rolloff_min_factor, loCfg.uhv_rolloff_decay);
    let Pnew = [0,0,0,0];
    for (const sp of SPECIES) {{
      const su = 1.0 / (1.0/(upCfg.nominal_N2_Ls*upCfg.relative_speed[sp]*fUp) + 1.0/CpUp[sp]);
      const sl = 1.0 / (1.0/(loCfg.nominal_N2_Ls*loCfg.relative_speed[sp]*fLo) + 1.0/CpLo[sp]);
      S_up_eff[sp] = su; S_lo_eff[sp] = sl;
      const A = [
        [C01[sp], -C01[sp], 0, 0],
        [-C01[sp], C01[sp]+C12[sp]+su, -C12[sp], 0],
        [0, -C12[sp], C12[sp]+C23[sp]+sl, -C23[sp]],
        [0, 0, -C23[sp], C23[sp]],
      ];
      const pv = solve4x4(A, Q[sp]);
      for (let j=0;j<4;j++) Pnew[j] += pv[j];
    }}
    let rel = 0;
    for (let j=0;j<4;j++) rel = Math.max(rel, Math.abs(Pnew[j]-Pest[j])/Math.max(Pnew[j],1e-30));
    trace.push({{iter:it, fUp, fLo, S_up_N2:S_up_eff.N2, S_lo_N2:S_lo_eff.N2, P_tip:Pnew[0], P_up:Pnew[1], P_lo:Pnew[2], P_bore:Pnew[3], rel}});
    if (rel < 1e-13 && it >= 2) {{ Pest = Pnew; break; }}
    if (it < 4) {{
      Pest = Pest.map((v,j) => Math.exp(0.45*Math.log(Math.max(v,1e-20)) + 0.55*Math.log(Math.max(Pnew[j],1e-20))));
    }} else {{
      Pest = Pnew;
    }}
  }}
  return {{P_tip:Pest[0], P_upper:Pest[1], P_lower:Pest[2], P_bore:Pest[3], S_up_eff, S_lo_eff, trace}};
}}

// Turbo colormap approximation for canvas colorbar & profile
function turboRGB(t) {{
  t = Math.max(0, Math.min(1, t));
  const r = Math.round(255 * Math.max(0, Math.min(1, 0.1357 + t*(4.6154 + t*(-42.6603 + t*(132.1311 + t*(-152.9424 + t*59.2864)))))));
  const g = Math.round(255 * Math.max(0, Math.min(1, 0.0914 + t*(2.2642 + t*(1.4022 + t*(-14.5569 + t*(15.0598 - t*4.2597)))))));
  const b = Math.round(255 * Math.max(0, Math.min(1, 0.1067 + t*(12.6419 + t*(-60.5820 + t*(110.3628 + t*(-89.9031 + t*27.3482)))))));
  return [r, g, b];
}}

let currentMap = null;
let currentState = null;

function drawProfileCanvas(res, bottomEnv) {{
  const cv = document.getElementById("profileCanvas");
  const ctx = cv.getContext("2d");
  ctx.fillStyle = "#070c18";
  ctx.fillRect(0, 0, cv.width, cv.height);

  const sp = DATA.spatial_tpmc;
  const gm = sp.grid_meta;
  const baseMap = bottomEnv === "ambient_1atm" ? sp.P_map_ambient_torr : sp.P_map_guard_torr;
  const baseCase = bottomEnv === "ambient_1atm" ? DATA.cases.ambient_esd_on : DATA.cases.guard_vac_esd_on;
  const scaleUp = res.P_upper / baseCase.P_upper_torr;
  const scaleLo = res.P_lower / baseCase.P_lower_torr;

  const ox = 290, oy = 40, sc = 1.38; // mm -> px
  const toX = x => ox + x * sc;
  const toY = z => oy + z * sc;
  const lmin = Math.log10(3e-11), lmax = Math.log10(1e-8);

  currentMap = {{ox, oy, sc, gm, baseMap, scaleUp, scaleLo}};

  for (let iz=0; iz<gm.nz; iz++) {{
    const zc = sp.z_centers_mm[iz];
    const sf = zc < 254.2 ? scaleUp : scaleLo;
    for (let ix=0; ix<gm.nx; ix++) {{
      const v = baseMap[iz][ix];
      if (v === null) continue;
      const pv = v * sf;
      const t = (Math.log10(Math.max(pv, 1e-12)) - lmin) / (lmax - lmin);
      const [r,g,b] = turboRGB(t);
      ctx.fillStyle = `rgb(${{r}},${{g}},${{b}})`;
      const x0 = toX(gm.x_min + ix * gm.dx);
      const y0 = toY(gm.z_min + iz * gm.dz);
      ctx.fillRect(x0, y0, gm.dx*sc + 0.6, gm.dz*sc + 0.6);
    }}
  }}

  // CAD Walls & Flanges
  const rect = (x,z,w,h,fc,ec="#0f172a") => {{ ctx.fillStyle=fc; ctx.fillRect(toX(x),toY(z),w*sc,h*sc); ctx.strokeStyle=ec; ctx.lineWidth=1; ctx.strokeRect(toX(x),toY(z),w*sc,h*sc); }};
  for (const s of [-1,1]) {{
    rect(s>0?15.5:-76.2, 0, 60.7, 19.8, "#64748b");
    rect(s>0?50.8:-60.0, 18.8, 9.2, 2.0, "#ea580c");
    rect(s>0?70:-73, 19.8, 3, 199.4, "#475569");
    rect(s>0?8:-73, 215.2, 65, 4, "#475569");
    rect(s>0?10.5:-76.2, 219.2, 65.7, 70, "#2563eb");
    rect(s>0?17.2:-62.5, 228, 45.3, 52.4, "#ea580c");
    rect(s>0?0.4:-8, 253.7, 7.6, 1.5, "#facc15");
    rect(s>0?8:-73, 289.2, 65, 4, "#475569");
    rect(s>0?70:-73, 289.2, 3, 88, "#475569");
    rect(s>0?50.8:-60.0, 376.2, 9.2, 2.0, "#ea580c");
    rect(s>0?8:-76.2, 377.2, 68.2, 19.8, "#64748b");
    // Bottom Viton 75 O-ring circle
    ctx.beginPath(); ctx.arc(toX(s*11.45), toY(396.0), 2.1, 0, 2*Math.PI); ctx.fillStyle="#f43f5e"; ctx.fill();
  }}
  rect(-18.5, 24, 37, 71, "#cbd5e1");
  rect(-25, 95, 50, 16.5, "#ef4444");
  rect(-8.7, 111.5, 17.4, 18.6, "#eab308");
  rect(-23.6, 130.9, 23.2, 3.6, "#ec4899"); rect(0.4, 130.9, 23.2, 3.6, "#ec4899");
  rect(-28.4, 144, 25.4, 14.5, "#10b981"); rect(3, 144, 25.4, 14.5, "#10b981");
  rect(-24, 397, 48, 8, "#94a3b8");

  // Pump labels
  rect(110, 108, 42, 64, "#1e3a5f", "#38bdf8");
  ctx.fillStyle="#e0f2fe"; ctx.font="bold 11px Segoe UI"; ctx.textAlign="center";
  ctx.fillText("Agilent", toX(131), toY(130)); ctx.fillText("Diode", toX(131), toY(144)); ctx.fillText("25 L/s", toX(131), toY(158));

  rect(-152, 300, 42, 64, "#134e4a", "#2dd4bf");
  ctx.fillStyle="#ccfbf1";
  ctx.fillText("Agilent", toX(-131), toY(322)); ctx.fillText("StarCell", toX(-131), toY(336)); ctx.fillText("20 L/s", toX(-131), toY(350));

  // Reference Colorbar on right of canvas
  const cbx = 615, cby = 50, cbw = 24, cbh = 510;
  for (let py=0; py<cbh; py++) {{
    const t = 1.0 - py / cbh;
    const [r,g,b] = turboRGB(t);
    ctx.fillStyle = `rgb(${{r}},${{g}},${{b}})`;
    ctx.fillRect(cbx, cby + py, cbw, 1.5);
  }}
  ctx.strokeStyle = "#64748b"; ctx.strokeRect(cbx, cby, cbw, cbh);
  ctx.fillStyle = "#f8fafc"; ctx.font = "bold 12px Segoe UI"; ctx.textAlign = "center";
  ctx.fillText("參考色 Bar (Torr)", cbx + 36, cby - 14);
  ctx.font = "11px Segoe UI"; ctx.textAlign = "left";
  for (const tk of [3e-11, 5e-11, 1e-10, 2e-10, 5e-10, 1e-9, 2e-9, 5e-9, 1e-8]) {{
    const ty = cby + cbh * (1.0 - (Math.log10(tk)-lmin)/(lmax-lmin));
    ctx.strokeStyle = "#cbd5e1"; ctx.beginPath(); ctx.moveTo(cbx+cbw, ty); ctx.lineTo(cbx+cbw+5, ty); ctx.stroke();
    ctx.fillStyle = "#e2e8f0"; ctx.fillText(tk.toExponential(0), cbx+cbw+9, ty+4);
  }}
}}

function recompute() {{
  const env = document.getElementById("selEnv").value;
  const seal = document.getElementById("selSeal").value;
  const esd = document.getElementById("selEsd").value === "on";
  const apD = parseFloat(document.getElementById("slAp").value);
  const rh = parseFloat(document.getElementById("slRh").value);
  document.getElementById("lblAp").textContent = apD.toFixed(2) + " mm";
  document.getElementById("lblRh").textContent = rh + " %";

  const res = solve4NodeJS(env, seal, esd, apD, rh);
  currentState = res;
  drawProfileCanvas(res, env);

  const denkaOk = res.P_tip < 2e-9;
  document.getElementById("kpiRow").innerHTML = `
    <div class="kpi"><div class="lbl">發射區 Tip / Extractor 壓強</div><div class="val ${{denkaOk?'ok':'hot'}}">${{res.P_tip.toExponential(2)}} Torr</div><div class="note">DENKA 規範 &lt;2e-9 (${{(2e-9/res.P_tip).toFixed(1)}}× 餘裕)</div></div>
    <div class="kpi"><div class="lbl">上腔主空間 (25L Diode)</div><div class="val ok">${{res.P_upper.toExponential(2)}} Torr</div><div class="note">S_eff(N₂)=${{res.S_up_eff.N2.toFixed(2)}} / H₂=${{res.S_up_eff.H2.toFixed(1)}} L/s</div></div>
    <div class="kpi"><div class="lbl">下腔主空間 (20L StarCell)</div><div class="val ${{res.P_lower<1e-9?'ok':'warn'}}">${{res.P_lower.toExponential(2)}} Torr</div><div class="note">壓差比 ${{(res.P_lower/res.P_tip).toFixed(1)}}× ｜ S_eff(H₂O)=${{res.S_lo_eff.H2O.toFixed(2)}} L/s</div></div>
    <div class="kpi"><div class="lbl">底孔 Ø16 mm Viton 75 局域壓強</div><div class="val ${{res.P_bore<1e-9?'ok':'hot'}}">${{res.P_bore.toExponential(2)}} Torr</div><div class="note">AS568-117 (ID 20.29 / CSD 2.62 mm)</div></div>
  `;

  document.getElementById("pumpSpeedBox").innerHTML = `
    <strong>最終收斂有效抽速（含 CF35 管頸 L=40 mm 氣導串聯與 UHV Roll-off）：</strong><br/>
    • 上腔 <b>Agilent 25L Diode</b>：N₂ = <b>${{res.S_up_eff.N2.toFixed(2)}} L/s</b>、H₂ = <b>${{res.S_up_eff.H2.toFixed(2)}} L/s</b>、H₂O = <b>${{res.S_up_eff.H2O.toFixed(2)}} L/s</b>、Ar = <b>${{res.S_up_eff.Ar.toFixed(2)}} L/s</b><br/>
    • 下腔 <b>Agilent 20L StarCell</b>：N₂ = <b>${{res.S_lo_eff.N2.toFixed(2)}} L/s</b>、H₂ = <b>${{res.S_lo_eff.H2.toFixed(2)}} L/s</b>、H₂O = <b>${{res.S_lo_eff.H2O.toFixed(2)}} L/s</b>、Ar = <b>${{res.S_lo_eff.Ar.toFixed(2)}} L/s</b>
  `;

  let itHtml = "<tr><th>Iter</th><th>f_up</th><th>S_up(N₂)</th><th>P_tip (Torr)</th><th>f_lo</th><th>S_lo(N₂)</th><th>P_lower (Torr)</th><th>Rel Δ</th></tr>";
  for (const r of res.trace.slice(0, 12)) {{
    itHtml += `<tr><td>${{r.iter}}</td><td>${{r.fUp.toFixed(4)}}</td><td>${{r.S_up_N2.toFixed(2)}}</td><td>${{r.P_tip.toExponential(2)}}</td><td>${{r.fLo.toFixed(4)}}</td><td>${{r.S_lo_N2.toFixed(2)}}</td><td>${{r.P_lo.toExponential(2)}}</td><td>${{r.rel.toExponential(1)}}</td></tr>`;
  }}
  document.getElementById("iterTable").innerHTML = itHtml;
}}

function initSealTable() {{
  let h = "<tr><th>#</th><th>密封位置</th><th>尺寸 (CAD v2.1)</th><th>密封方式與材料</th><th>耐溫上限</th><th>審計結論</th></tr>";
  for (const s of SPEC.seal_audit_inventory) {{
    const cls = s.status.startsWith("PASS") ? "ok" : (s.status.includes("ACTION") ? "warn" : "hot");
    h += `<tr><td>${{s.id}}</td><td>${{s.location}}</td><td>${{s.size}}</td><td>${{s.seal}}</td><td>${{s.bake_limit_C}}°C</td><td><span class="pill ${{cls}}">${{s.status}}</span></td></tr>`;
  }}
  document.getElementById("sealTable").innerHTML = h;
}}

function attachHover() {{
  const cv = document.getElementById("profileCanvas");
  cv.addEventListener("mousemove", e => {{
    if (!currentMap) return;
    const rc = cv.getBoundingClientRect();
    const px = (e.clientX - rc.left) * (cv.width / rc.width);
    const py = (e.clientY - rc.top) * (cv.height / rc.height);
    const x_mm = (px - currentMap.ox) / currentMap.sc;
    const z_mm = (py - currentMap.oy) / currentMap.sc;
    const gm = currentMap.gm;
    const ix = Math.floor((x_mm - gm.x_min) / gm.dx);
    const iz = Math.floor((z_mm - gm.z_min) / gm.dz);
    const el = document.getElementById("probeReadout");
    if (ix >= 0 && ix < gm.nx && iz >= 0 && iz < gm.nz) {{
      const v = currentMap.baseMap[iz][ix];
      if (v !== null) {{
        const pv = v * (z_mm < 254.2 ? currentMap.scaleUp : currentMap.scaleLo);
        el.innerHTML = `游標位置 <b>x = ${{x_mm.toFixed(1)}} mm, z = ${{z_mm.toFixed(1)}} mm</b> → 空間壓強 <b>P = ${{pv.toExponential(2)}} Torr</b> (${{(pv*1.33322).toExponential(2)}} mbar)`;
        return;
      }}
    }}
    el.textContent = `游標位置 x = ${{x_mm.toFixed(1)}} mm, z = ${{z_mm.toFixed(1)}} mm（腔壁/電極實體或大氣側）`;
  }});
}}

function init() {{
  initSealTable();
  attachHover();
  recompute();
}}
init();
</script>
</body>
</html>
"""
    with open(OUT_HTML, "w", encoding="utf-8") as fp:
        fp.write(html)
    print(f"SAVED: {OUT_HTML}")


def main() -> None:
    with open(SPEC_PATH, "r", encoding="utf-8") as f:
        spec = json.load(f)
    with open(RES_PATH, "r", encoding="utf-8") as f:
        data = json.load(f)
    plot_hero_cross_section(spec, data)
    plot_iteration_and_comparison(spec, data)
    build_interactive_html(spec, data)


if __name__ == "__main__":
    main()
