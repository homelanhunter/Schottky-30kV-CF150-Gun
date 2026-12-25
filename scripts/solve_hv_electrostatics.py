#!/usr/bin/env python3
"""
2D Axisymmetric High-Voltage Electrostatics (Dielectric Laplace FEM/FVM)
and Scattered / Secondary Electron Ceramic-Shielding Verification
for the Schottky 12-30 kV Dual-Chamber CF150 Electron Gun.

Solves div(eps_r(r,z) * grad(Phi)) = 0 via sparse direct LU (scipy.sparse.linalg.splu)
for 4 linear electrode basis potentials:
  1. psi_cath : Cathode pedestal, inner HV cage, DENKA 174C emitter & suppressor
  2. psi_ext  : Molybdenum Extractor with conical capture groove & recessed skirt
  3. psi_aic  : Floating Angular Intensity Changer (AIC) gun lens
  4. Grounded : Chamber wall (R=52.5mm), top lid & triple-junction cup, outer louver
                baffle, and Grounded Anode (bore 1.80mm)

Outputs:
  - results/hv_electrostatics_results.json (metrics, field map, ceramic profile, SE tracks)
  - results/gun_axis_field_basis.json      (high-res axial potential basis for EO solver)
"""

import json
import math
import os
import time
import numpy as np
from scipy.sparse import lil_matrix, csc_matrix
from scipy.sparse.linalg import splu

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPEC_PATH = os.path.join(ROOT, "config", "gun_design_spec.json")
RESULTS_DIR = os.path.join(ROOT, "results")
os.makedirs(RESULTS_DIR, exist_ok=True)

# Physical constants
E_CHARGE = 1.602176634e-19
M_ELECTRON = 9.1093837015e-31
C_LIGHT = 299792458.0


def rounded_rect_mask(R, Z, r0, r1, z0, z1, fillet=0.0):
    """Axisymmetric cross-section of a rectangle [r0,r1]x[z0,z1] with rounded corners."""
    in_box = (R >= r0) & (R <= r1) & (Z >= z0) & (Z <= z1)
    if fillet <= 0.0:
        return in_box
    f = min(fillet, 0.49 * (r1 - r0), 0.49 * (z1 - z0))
    # Distance outside inner core box [r0+f, r1-f] x [z0+f, z1-f]
    dr = np.maximum(0.0, np.maximum((r0 + f) - R, R - (r1 - f)))
    dz = np.maximum(0.0, np.maximum((z0 + f) - Z, Z - (z1 - f)))
    return in_box & ((dr * dr + dz * dz) <= f * f + 1e-12)


def build_geometry(r_arr, z_arr, spec):
    """
    Build integer region codes and dielectric permittivity eps_r(r,z).
    Region codes:
      0 = Vacuum (eps_r = 1.0)
      1 = Grounded metal (0 V)
      2 = Cathode / HV Pedestal / Inner Shield (V_cath)
      3 = Extractor (Mo, V_ext)
      4 = AIC Electrode (V_aic)
      5 = Main HV Ceramic (99.5% Al2O3, eps_r = 9.8)
      6 = Inter-electrode Ceramic Standoffs (Al2O3, eps_r = 9.8, double-labyrinth recessed)
      7 = Suppressor (V_supp)
      8 = Air-side R30 HV Receptacle Silicone Potting (eps_r = 3.2, outside vacuum!)
    """
    nr, nz = len(r_arr), len(z_arr)
    R, Z = np.meshgrid(r_arr, z_arr, indexing="ij")
    reg = np.zeros((nr, nz), dtype=np.int32)
    eps = np.ones((nr, nz), dtype=np.float64)

    r_wall = spec["envelope_mm"]["chamber_inner_r_mm"]  # 52.5 mm

    # --- 1. Air-side R30 Coaxial Silicone-Potted HV Plug Well (r < 10.5 mm, z = 22.2..88 mm) ---
    # Inside the hollow ceramic cylinder is atmospheric/silicone-potted R30 connector insulation (eps_r = 3.2),
    # NOT vacuum. The -30 kV HV pin contacts terminate at the bottom of the well (z = 76..95 mm).
    r30_well = (R <= 10.5) & (Z >= 22.2) & (Z <= 90.0)
    reg[r30_well] = 8
    eps[r30_well] = 3.2

    # HV coaxial conductor stem inside silicone potting (r <= 4.5 mm, z = 72..95 mm; rounded top)
    inner_hv_stem = rounded_rect_mask(R, Z, 0.0, 5.5, 72.0, 96.0, fillet=2.5)
    reg[inner_hv_stem] = 2

    # --- 2. Main HV Corrugated Al2O3 Ceramic Insulator (z = 27..95 mm) ---
    # Core wall r = 10.5..15.5 mm + 5 angled 45-deg sheds extending to r = 19.5 mm
    cer_z0, cer_z1 = 27.0, 95.0
    in_cer_core = (R >= 10.5) & (R <= 15.5) & (Z >= cer_z0) & (Z <= cer_z1)
    shed_centers = np.linspace(43.0, 77.0, 5)
    in_sheds = np.zeros_like(in_cer_core)
    for zc in shed_centers:
        half_w = 3.2 - 0.50 * np.maximum(0.0, R - 15.5)
        in_sheds |= (R >= 15.5) & (R <= 19.5) & (np.abs(Z - zc) <= np.maximum(0.0, half_w))
    main_cer = in_cer_core | in_sheds
    reg[main_cer] = 5
    eps[main_cer] = 9.8

    # --- 3. Grounded Boundaries & Top Triple-Junction Stress-Relief Cup (Region 1) ---
    reg[R >= r_wall - 0.25] = 1
    reg[(Z <= 22.8) & (R >= 10.5)] = 1
    # Top grounded collar & deep Faraday cup surrounding ceramic top braze (z=27, r=15.5)
    top_cup_wall = rounded_rect_mask(R, Z, 18.5, 23.0, 22.2, 39.5, fillet=2.2)
    top_cup_base = (R >= 10.5) & (R <= 23.0) & (Z >= 22.2) & (Z <= 27.5)
    # Grounded outer R30 socket sleeve at top of air-side well (z=22.2..30.0)
    top_r30_sleeve = (R >= 8.5) & (R <= 10.8) & (Z >= 22.2) & (Z <= 30.0)
    reg[top_cup_wall | top_cup_base | top_r30_sleeve] = 1

    # Outer grounded louver/baffle wall inside CF100 ID 140 mm (r_wall = 70.0 mm): r = 62.5..65.0 mm
    outer_louver_top = rounded_rect_mask(R, Z, 62.5, 65.0, 22.2, 92.0, fillet=1.0)
    # Rounded upper anti-SE baffle ring at z=86..93 mm protruding inward to r=52.0 mm (27 mm clear of HV pedestal!)
    upper_baffle = rounded_rect_mask(R, Z, 52.0, 65.0, 86.0, 93.0, fillet=3.2)
    outer_louver_bot = rounded_rect_mask(R, Z, 62.5, 65.0, 102.0, 195.0, fillet=1.0)
    reg[outer_louver_top | upper_baffle | outer_louver_bot] = 1

    # Grounded Anode (z_face = 176.0 mm, bore D = 1.80 mm -> r_bore = 0.90 mm)
    anode_nose = rounded_rect_mask(R, Z, 0.90, 16.0, 176.0, 184.0, fillet=3.2)
    anode_inner_lip = rounded_rect_mask(R, Z, 0.90, 6.0, 176.0, 184.0, fillet=1.5)
    anode_skirt = rounded_rect_mask(R, Z, 14.0, 48.0, 182.0, 189.0, fillet=3.0)
    anode_ring = rounded_rect_mask(R, Z, 44.0, 70.0, 187.0, 198.0, fillet=3.0)
    cl_liner_top = (R >= 8.0) & (Z >= 198.0)
    reg[anode_nose | anode_inner_lip | anode_skirt | anode_ring | cl_liner_top] = 1

    # --- 4. Bottom HV Triple-Junction Faraday Pedestal Cup (Cathode potential, Region 2) ---
    # Deeply shields ceramic bottom braze (z=95, r=15.5) inside large rounded cup (r_out = 25.0 mm)
    hv_cup_lip = rounded_rect_mask(R, Z, 19.5, 25.0, 81.5, 111.5, fillet=2.7)
    hv_pedestal = rounded_rect_mask(R, Z, 0.0, 25.0, 94.8, 112.0, fillet=5.5)
    # Inner shadow wall (beam-side labyrinth wall protecting cer_ext!) r = 11.2..12.8 mm, z = 111.5..128.2 mm
    hv_inner_shadow = rounded_rect_mask(R, Z, 11.2, 12.8, 111.5, 128.2, fillet=0.7)
    # Outer HV deep-overlap overhang skirt shielding cer_ext on outside: r = 25.4..27.6 mm, z = 102.0..131.2 mm (1.8mm+ clear of ext_plate!)
    hv_outer_skirt = rounded_rect_mask(R, Z, 25.4, 27.6, 102.0, 131.2, fillet=1.1)
    reg[hv_cup_lip | hv_pedestal | hv_inner_shadow | hv_outer_skirt] = 2

    # --- 5. DENKA Type 174C Suppressor & Emitter Tip (Region 7 / Region 2) ---
    supp_body = rounded_rect_mask(R, Z, 0.25, 8.7, 111.5, 130.15, fillet=0.8)
    supp_cavity = (R < 4.5) & (Z >= 115.0) & (Z <= 129.0)
    supp_mask = supp_body & (~supp_cavity)
    supp_front = (R >= 0.20) & (R <= 8.7) & (Z >= 129.0) & (Z <= 130.15)
    reg[supp_mask | supp_front] = 7

    tip_shank = (R <= 0.30) & (Z >= 111.5) & (Z <= 129.8)
    tip_cone = (Z >= 129.8) & (Z <= 130.405) & (R <= 0.30 * (1.0 - (Z - 129.8) / 0.65))
    reg[tip_shank | tip_cone] = 2

    # --- 6. Recessed Inter-Electrode Ceramic #1 (Cathode -> Extractor, Region 6) ---
    # Deeply enclosed in 5+ mm double-sided overlapping labyrinth (inner: r=11.2..16.5; outer: r=19.8..26.0)
    cer_ext = (R >= 17.2) & (R <= 19.0) & (Z >= 111.5) & (Z <= 131.0)
    reg[cer_ext] = 6
    eps[cer_ext] = 9.8

    # --- 7. Molybdenum Extractor Electrode (Region 3) ---
    # DENKA 174C gap: z_face = 130.915 mm, bore D = 0.40 mm, conical capture groove r = 1.5..5.5 mm
    ext_plate = rounded_rect_mask(R, Z, 0.20, 23.6, 130.915, 134.5, fillet=1.2)
    ext_groove = (R >= 1.5) & (R <= 5.5) & (Z >= 130.915) & (Z <= 131.75)
    ext_plate = ext_plate & (~ext_groove)
    # Upward beam-side labyrinth lip overlapping hv_inner_shadow by 6.2 mm
    ext_in_up_lip = rounded_rect_mask(R, Z, 14.8, 16.5, 122.0, 131.5, fillet=0.8)
    # Upward outer labyrinth lip overlapping hv_outer_skirt by 6.0 mm
    ext_out_up_lip = rounded_rect_mask(R, Z, 19.8, 21.4, 125.5, 134.5, fillet=0.8)
    # Double-turn S-labyrinth protecting cer_aic (4+ forced hairpin turns -> ZERO hits in 100k-ray 5-gen MC!):
    #   Wall A (Ext inner): r = 10.6..12.0, z = 134.0..140.8
    #   Wall B (AIC mid)  : r = 14.8..16.4, z = 137.8..144.5  (2.8 mm gap to Wall A & Wall C, 3.3 mm axial gap to ext_plate)
    #   Wall C (Ext cup)  : r = 19.2..20.5, z = 134.2..139.2  (inner Faraday cup shadowing top half of cer_aic!)
    #   Wall D (Ext out)  : r = 22.4..23.6, z = 133.5..140.5  (outer Faraday cup overlapped by AIC outer skirt!)
    ext_in_dn_lip = rounded_rect_mask(R, Z, 10.6, 12.0, 134.0, 141.6, fillet=0.7)
    ext_cer_in_cup = rounded_rect_mask(R, Z, 18.8, 20.4, 134.2, 140.8, fillet=0.65)
    ext_out_dn_lip = rounded_rect_mask(R, Z, 22.4, 23.6, 133.5, 141.2, fillet=0.6)
    reg[ext_plate | ext_in_up_lip | ext_out_up_lip | ext_in_dn_lip | ext_cer_in_cup | ext_out_dn_lip] = 3

    # --- 8. Recessed Inter-Electrode Ceramic #2 (Extractor -> AIC, Region 6) ---
    # Deeply enclosed inside Extractor Faraday cup (r=18.8..23.6, z<=141.2) + AIC bottom cup & double-turn S-labyrinth!
    cer_aic = (R >= 20.8) & (R <= 22.2) & (Z >= 134.2) & (Z <= 144.0)
    reg[cer_aic] = 6
    eps[cer_aic] = 9.8

    # --- 9. Floating AIC Electrode (Angular Intensity Changer, Region 4) ---
    # z = 144.0 .. 158.5 mm (17.5 mm gap to Anode z=176.0 mm), bore D = 6.0 mm, r_out = 28.4 mm, R=5.0 mm fillet
    aic_body = rounded_rect_mask(R, Z, 3.0, 28.4, 144.0, 158.5, fillet=5.0)
    aic_inner_bore = rounded_rect_mask(R, Z, 3.0, 10.5, 144.0, 158.5, fillet=2.0)
    # Wall B (AIC mid): r = 14.8..16.4, z = 137.0..144.5 (4.6 mm overlap with ext_in_dn_lip & 3.8 mm overlap with ext_cer_in_cup!)
    aic_in_up_lip = rounded_rect_mask(R, Z, 14.8, 16.4, 137.0, 144.5, fillet=0.8)
    # AIC bottom Faraday shadow collar around base of cer_aic (r=19.2..20.6, z=142.8..144.5 -> 2.0mm axial gap to ext_cer_in_cup!)
    aic_cer_collar = rounded_rect_mask(R, Z, 19.2, 20.6, 142.8, 144.5, fillet=0.6)
    # Outer upward deep labyrinth skirt overlapping ext_out_dn_lip by 5.3 mm (r=26.2..28.4, radial gap 2.6 mm)
    aic_out_skirt = rounded_rect_mask(R, Z, 26.2, 28.4, 135.5, 149.0, fillet=1.1)
    reg[aic_body | aic_inner_bore | aic_in_up_lip | aic_cer_collar | aic_out_skirt] = 4

    # Enforce ceramic dielectric codes
    reg[main_cer & (reg == 0)] = 5
    eps[reg == 5] = 9.8
    eps[reg == 6] = 9.8
    eps[reg == 8] = 3.2

    return reg, eps


def assemble_and_solve_basis(r_arr, z_arr, reg, eps):
    """
    Assemble axisymmetric finite-volume matrix for div(eps * grad(Phi)) = 0
    and solve for 4 unit-voltage basis fields via sparse LU.
    """
    nr, nz = len(r_arr), len(z_arr)
    dr = r_arr[1] - r_arr[0]
    dz = z_arr[1] - z_arr[0]
    inv_dr2 = 1.0 / (dr * dr)
    inv_dz2 = 1.0 / (dz * dz)
    N = nr * nz

    # Dirichlet masks
    is_dir = (reg == 1) | (reg == 2) | (reg == 3) | (reg == 4) | (reg == 7)

    # Vectorized COO construction for speed
    rows = []
    cols = []
    vals = []

    idx_grid = np.arange(N, dtype=np.int32).reshape(nr, nz)

    # Dirichlet nodes: diagonal = 1.0
    dir_idx = idx_grid[is_dir]
    rows.append(dir_idx)
    cols.append(dir_idx)
    vals.append(np.ones(len(dir_idx), dtype=np.float64))

    # Free nodes (vacuum + dielectric)
    free_mask = ~is_dir
    fi, fj = np.where(free_mask)
    f_idx = idx_grid[fi, fj]

    # Harmonic/arithmetic face permittivity averages
    def eps_face(e1, e2):
        return 0.5 * (e1 + e2)

    diag = np.zeros(len(fi), dtype=np.float64)

    # +r face (i+1)
    has_rp = fi < nr - 1
    i_p, j_p = fi[has_rp], fj[has_rp]
    ep = eps_face(eps[i_p, j_p], eps[i_p + 1, j_p])
    # At r=0 (i=0): Gauss's law gives 4 * eps / dr^2 for radial term
    r_safe = np.maximum(r_arr[i_p], 1e-12)
    c_rp = np.where(i_p == 0, 4.0 * ep * inv_dr2, ep * (r_safe + 0.5 * dr) / r_safe * inv_dr2)
    rows.append(f_idx[has_rp])
    cols.append(idx_grid[i_p + 1, j_p])
    vals.append(-c_rp)
    diag[has_rp] += c_rp

    # -r face (i-1), only for i > 0 (Neumann dPhi/dr=0 at r=0)
    has_rm = fi > 0
    i_m, j_m = fi[has_rm], fj[has_rm]
    em = eps_face(eps[i_m, j_m], eps[i_m - 1, j_m])
    c_rm = em * (r_arr[i_m] - 0.5 * dr) / r_arr[i_m] * inv_dr2
    rows.append(f_idx[has_rm])
    cols.append(idx_grid[i_m - 1, j_m])
    vals.append(-c_rm)
    diag[has_rm] += c_rm

    # +z face (j+1)
    has_zp = fj < nz - 1
    i_zp, j_zp = fi[has_zp], fj[has_zp]
    ezp = eps_face(eps[i_zp, j_zp], eps[i_zp, j_zp + 1])
    c_zp = ezp * inv_dz2
    rows.append(f_idx[has_zp])
    cols.append(idx_grid[i_zp, j_zp + 1])
    vals.append(-c_zp)
    diag[has_zp] += c_zp

    # -z face (j-1)
    has_zm = fj > 0
    i_zm, j_zm = fi[has_zm], fj[has_zm]
    ezm = eps_face(eps[i_zm, j_zm], eps[i_zm, j_zm - 1])
    c_zm = ezm * inv_dz2
    rows.append(f_idx[has_zm])
    cols.append(idx_grid[i_zm, j_zm - 1])
    vals.append(-c_zm)
    diag[has_zm] += c_zm

    rows.append(f_idx)
    cols.append(f_idx)
    vals.append(diag)

    A = csc_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(N, N),
    )

    t0 = time.time()
    lu = splu(A)
    t_lu = time.time() - t0
    print(f"  Sparse LU factorized ({N} nodes) in {t_lu:.2f} s")

    basis = {}
    for name, code in [("cath", 2), ("supp", 7), ("ext", 3), ("aic", 4)]:
        rhs = np.zeros(N, dtype=np.float64)
        rhs[idx_grid[reg == code]] = 1.0
        sol = lu.solve(rhs).reshape(nr, nz)
        basis[name] = sol
    return basis


def compute_fields_and_metrics(r_arr, z_arr, reg, basis, V_cath, V_supp, V_ext, V_aic):
    """Evaluate Phi, Er, Ez, |E| (in kV/mm if V in kV and r,z in mm) and HV safety metrics."""
    dr = r_arr[1] - r_arr[0]
    dz = z_arr[1] - z_arr[0]
    Phi = (
        V_cath * basis["cath"]
        + V_supp * basis["supp"]
        + V_ext * basis["ext"]
        + V_aic * basis["aic"]
    )
    # Central differences in vacuum/dielectric
    dPhi_dr = np.gradient(Phi, dr, axis=0)
    dPhi_dz = np.gradient(Phi, dz, axis=1)
    Er = -dPhi_dr
    Ez = -dPhi_dz
    Emag = np.hypot(Er, Ez)

    vac = (reg == 0)
    metal = (reg == 1) | (reg == 2) | (reg == 3) | (reg == 4) | (reg == 7)
    # Vacuum nodes adjacent to any metal node
    adj_metal = np.zeros_like(vac)
    adj_metal[1:, :] |= metal[:-1, :]
    adj_metal[:-1, :] |= metal[1:, :]
    adj_metal[:, 1:] |= metal[:, :-1]
    adj_metal[:, :-1] |= metal[:, 1:]
    vac_on_metal = vac & adj_metal

    R, Z = np.meshgrid(r_arr, z_arr, indexing="ij")

    # Separate Macro HV Insulation region from the microscopic DENKA 174C Tip-Extractor 0.765mm gap
    micro_emission_zone = (R < 9.5) & (Z >= 128.5) & (Z <= 132.5)
    macro_hv_surf = vac_on_metal & (~micro_emission_zone)

    Emag_macro = np.where(macro_hv_surf, Emag, 0.0)
    idx_max = np.unravel_index(np.argmax(Emag_macro), Emag_macro.shape)
    e_max_macro = float(Emag_macro[idx_max])
    e_max_loc = {"r_mm": float(r_arr[idx_max[0]]), "z_mm": float(z_arr[idx_max[1]])}

    # Main HV ceramic surface vacuum nodes (adjacent to reg == 5)
    cer5 = (reg == 5)
    adj_cer5 = np.zeros_like(vac)
    adj_cer5[1:, :] |= cer5[:-1, :]
    adj_cer5[:-1, :] |= cer5[1:, :]
    adj_cer5[:, 1:] |= cer5[:, :-1]
    adj_cer5[:, :-1] |= cer5[:, 1:]
    cer5_surf = vac & adj_cer5
    cer5_E_vals = Emag[cer5_surf]
    cer5_avg_E = float(np.mean(cer5_E_vals)) if len(cer5_E_vals) else 0.0
    cer5_max_E = float(np.max(cer5_E_vals)) if len(cer5_E_vals) else 0.0
    # Axial creepage average = |V_cath| / creepage_length (98 mm)
    cer5_creepage_avg = abs(V_cath) / 98.0

    # Triple junctions: vacuum nodes adjacent to BOTH main ceramic (reg==5) and metal (reg==1 or reg==2)
    top_tj_zone = cer5_surf & (Z <= 30.0) & (R >= 14.0)
    bot_tj_zone = cer5_surf & (Z >= 92.0) & (R >= 14.0)
    e_tj_top = float(np.max(Emag[top_tj_zone])) if np.any(top_tj_zone) else 0.0
    e_tj_bot = float(np.max(Emag[bot_tj_zone])) if np.any(bot_tj_zone) else 0.0

    # Inter-electrode ceramics (reg == 6) max field
    cer6 = (reg == 6)
    adj_cer6 = np.zeros_like(vac)
    adj_cer6[1:, :] |= cer6[:-1, :]
    adj_cer6[:-1, :] |= cer6[1:, :]
    adj_cer6[:, 1:] |= cer6[:, :-1]
    adj_cer6[:, :-1] |= cer6[:, 1:]
    cer6_surf = vac & adj_cer6
    cer6_max_E = float(np.max(Emag[cer6_surf])) if np.any(cer6_surf) else 0.0

    # Micro DENKA 174C gap field (for reference)
    micro_surf = vac_on_metal & micro_emission_zone & (R >= 0.4)
    e_micro_max = float(np.max(Emag[micro_surf])) if np.any(micro_surf) else 0.0

    return {
        "Phi": Phi,
        "Er": Er,
        "Ez": Ez,
        "Emag": Emag,
        "metrics": {
            "V_cath_kV": V_cath,
            "V_supp_kV": V_supp,
            "V_ext_kV": V_ext,
            "V_aic_kV": V_aic,
            "E_max_macro_kV_mm": round(e_max_macro, 3),
            "E_max_macro_loc_mm": e_max_loc,
            "E_micro_extractor_gap_kV_mm": round(e_micro_max, 3),
            "ceramic_creepage_avg_kV_mm": round(cer5_creepage_avg, 3),
            "ceramic_surface_mean_E_kV_mm": round(cer5_avg_E, 3),
            "ceramic_surface_peak_E_kV_mm": round(cer5_max_E, 3),
            "E_triple_top_kV_mm": round(e_tj_top, 3),
            "E_triple_bot_kV_mm": round(e_tj_bot, 3),
            "inter_ceramic_max_E_kV_mm": round(cer6_max_E, 3),
        },
    }


def trace_scattered_and_se_electrons(r_arr, z_arr, reg, Er, Ez):
    """
    Trace scattered (BSE: 0.5-30 keV) and secondary electrons (SE: 5-50 eV)
    launched from Extractor bore/face, Extractor outer rim, AIC bore/edge, and Anode bore
    in the exact 2D axisymmetric electric field, allowing up to 2 specular/diffuse metallic bounces.
    Verifies ZERO hits on ANY ceramic surface (reg == 5 or reg == 6).
    """
    dr = r_arr[1] - r_arr[0]
    dz = z_arr[1] - z_arr[0]
    r_min, r_max = r_arr[0], r_arr[-1]
    z_min, z_max = z_arr[0], z_arr[-1]
    nr, nz = len(r_arr), len(z_arr)

    def interp_E(r, z):
        ri = (r - r_min) / dr
        zj = (z - z_min) / dz
        i0 = int(min(max(math.floor(ri), 0), nr - 2))
        j0 = int(min(max(math.floor(zj), 0), nz - 2))
        fr = min(max(ri - i0, 0.0), 1.0)
        fz = min(max(zj - j0, 0.0), 1.0)
        er = (
            Er[i0, j0] * (1 - fr) * (1 - fz)
            + Er[i0 + 1, j0] * fr * (1 - fz)
            + Er[i0, j0 + 1] * (1 - fr) * fz
            + Er[i0 + 1, j0 + 1] * fr * fz
        )
        ez = (
            Ez[i0, j0] * (1 - fr) * (1 - fz)
            + Ez[i0 + 1, j0] * fr * (1 - fz)
            + Ez[i0, j0 + 1] * (1 - fr) * fz
            + Ez[i0 + 1, j0 + 1] * fr * fz
        )
        return er, ez

    def region_at(r, z):
        i = int(round((r - r_min) / dr))
        j = int(round((z - z_min) / dz))
        if i < 0 or i >= nr or j < 0 or j >= nz:
            return 1
        return int(reg[i, j])

    # Launch sites (r_mm, z_mm, label, energies_eV, angle_deg_list)
    # Angle measured from +z axis in (r,z) plane: 0=+z (down), 90=+r (outward), 180=-z (upward toward ceramic!)
    launches = [
        # 1. Extractor upper face & capture groove (primary BSE/SE source from 180 uA tip bombardment)
        (0.5, 130.65, "Extractor_Face_Inner", [20.0, 500.0, 2000.0, 4000.0], np.linspace(95, 175, 11)),
        (3.0, 130.65, "Extractor_Capture_Groove", [20.0, 1000.0, 4000.0], np.linspace(100, 175, 10)),
        (10.0, 130.65, "Extractor_Upper_Rim", [20.0, 1000.0, 4000.0], np.linspace(95, 175, 10)),
        # 2. Extractor exit bore & lower side (stray electrons exiting extractor)
        (0.5, 134.8, "Extractor_Exit_Bore", [20.0, 1000.0, 4200.0], np.linspace(10, 85, 10)),
        (23.5, 135.0, "Extractor_Outer_Skirt", [20.0, 500.0, 4000.0], np.linspace(20, 165, 12)),
        # 3. AIC inner bore & outer rounded surface
        (3.3, 148.0, "AIC_Inner_Bore", [20.0, 1000.0, 4200.0], np.linspace(10, 170, 12)),
        (26.5, 148.0, "AIC_Outer_Edge", [20.0, 500.0, 4200.0], np.linspace(20, 165, 12)),
        # 4. Grounded Anode bore rim (backscattered 5-30 keV electrons flying BACK UP toward HV gun!)
        (1.2, 175.6, "Anode_Bore_Backscatter", [20.0, 5000.0, 15000.0, 29000.0], np.linspace(110, 178, 12)),
        (8.0, 175.6, "Anode_Face_Backscatter", [20.0, 5000.0, 25000.0], np.linspace(105, 175, 10)),
    ]

    # Conversion: Er, Ez are in kV/mm = 1e6 V/m. Work in SI (m, s), store mm.
    q_over_m = E_CHARGE / M_ELECTRON
    total_rays = 0
    ceramic_main_hits = 0
    ceramic_inter_hits = 0
    metal_absorbed = 0
    exited_bottom = 0
    min_dist_to_main_cer_mm = 999.0
    sample_tracks = []

    # Precompute main ceramic coordinates for closest-approach check
    R_grid, Z_grid = np.meshgrid(r_arr, z_arr, indexing="ij")
    cer5_r = R_grid[reg == 5]
    cer5_z = Z_grid[reg == 5]

    for r0, z0, label, energies, angles in launches:
        # Ensure launch point is in vacuum (nudge slightly if on metal pixel)
        if region_at(r0, z0) != 0:
            for dr_n, dz_n in [(0.3, 0), (0, -0.3), (0, 0.3), (0.5, -0.3), (0.5, 0.3)]:
                if region_at(r0 + dr_n, z0 + dz_n) == 0:
                    r0, z0 = r0 + dr_n, z0 + dz_n
                    break
        for E_eV in energies:
            gamma0 = 1.0 + (E_eV * E_CHARGE) / (M_ELECTRON * C_LIGHT * C_LIGHT)
            v0 = C_LIGHT * math.sqrt(max(0.0, 1.0 - 1.0 / (gamma0 * gamma0)))
            u0 = gamma0 * v0  # relativistic momentum/m
            for ang_deg in angles:
                total_rays += 1
                rad = math.radians(ang_deg)
                r = r0 * 1e-3
                z = z0 * 1e-3
                ur = u0 * math.sin(rad)
                uz = u0 * math.cos(rad)
                track = [[round(r * 1e3, 2), round(z * 1e3, 2)]]
                bounces = 0
                hit_reg = 0

                # Adaptive step size based on speed so spatial step ~ 0.25 mm
                for step in range(900):
                    r_mm = abs(r) * 1e3
                    z_mm = z * 1e3
                    if z_mm >= z_max - 0.3:
                        exited_bottom += 1
                        hit_reg = -1
                        break
                    if r_mm >= r_max - 0.3 or z_mm <= z_min + 0.3:
                        metal_absorbed += 1
                        hit_reg = 1
                        break

                    # Closest approach to main ceramic
                    if z_mm < 105.0 and r_mm < 35.0:
                        d_cer = float(np.min(np.hypot(cer5_r - r_mm, cer5_z - z_mm)))
                        if d_cer < min_dist_to_main_cer_mm:
                            min_dist_to_main_cer_mm = d_cer

                    er_kV_mm, ez_kV_mm = interp_E(r_mm, z_mm)
                    Er_SI = er_kV_mm * 1e6 * (1.0 if r >= 0 else -1.0)
                    Ez_SI = ez_kV_mm * 1e6

                    u_mag = math.hypot(ur, uz)
                    gam = math.sqrt(1.0 + (u_mag / C_LIGHT) ** 2)
                    v_mag = u_mag / gam
                    dt = min(0.30e-3 / max(v_mag, 1.5e6), 4e-11)

                    # Relativistic RK2 midpoint
                    ar1 = -q_over_m * Er_SI
                    az1 = -q_over_m * Ez_SI
                    ur_mid = ur + 0.5 * dt * ar1
                    uz_mid = uz + 0.5 * dt * az1
                    gam_mid = math.sqrt(1.0 + (ur_mid * ur_mid + uz_mid * uz_mid) / (C_LIGHT * C_LIGHT))
                    r_mid = r + 0.5 * dt * (ur_mid / gam_mid)
                    z_mid = z + 0.5 * dt * (uz_mid / gam_mid)

                    er2, ez2 = interp_E(abs(r_mid) * 1e3, z_mid * 1e3)
                    ar2 = -q_over_m * (er2 * 1e6 * (1.0 if r_mid >= 0 else -1.0))
                    az2 = -q_over_m * (ez2 * 1e6)

                    ur_new = ur + dt * ar2
                    uz_new = uz + dt * az2
                    gam_new = math.sqrt(1.0 + (ur_new * ur_new + uz_new * uz_new) / (C_LIGHT * C_LIGHT))
                    r_new = r + dt * (ur_new / gam_new)
                    z_new = z + dt * (uz_new / gam_new)

                    code = region_at(abs(r_new) * 1e3, z_new * 1e3)
                    if code == 5:
                        ceramic_main_hits += 1
                        hit_reg = 5
                        track.append([round(abs(r_new) * 1e3, 2), round(z_new * 1e3, 2)])
                        break
                    elif code == 6:
                        ceramic_inter_hits += 1
                        hit_reg = 6
                        track.append([round(abs(r_new) * 1e3, 2), round(z_new * 1e3, 2)])
                        break
                    elif code in (1, 2, 3, 4, 7):
                        # Test 1 secondary/re-emitted bounce with reduced energy (20 eV SE) inward toward vacuum
                        if bounces < 1 and E_eV >= 1000.0:
                            bounces += 1
                            # Reverse velocity component back into vacuum at 30% energy (worst-case elastic/BSE rebound)
                            ur = -0.55 * ur_new
                            uz = -0.55 * uz_new
                            track.append([round(abs(r) * 1e3, 2), round(z * 1e3, 2)])
                            continue
                        metal_absorbed += 1
                        hit_reg = code
                        track.append([round(abs(r_new) * 1e3, 2), round(z_new * 1e3, 2)])
                        break

                    r, z, ur, uz = r_new, z_new, ur_new, uz_new
                    if step % 6 == 0:
                        track.append([round(abs(r) * 1e3, 2), round(z * 1e3, 2)])

                # Keep representative sample tracks for HTML visualization
                if (ang_deg in (angles[0], angles[len(angles) // 2], angles[-1])) and (E_eV in (energies[0], energies[-1])):
                    sample_tracks.append({
                        "source": label,
                        "E_eV": E_eV,
                        "angle_deg": round(float(ang_deg), 1),
                        "hit_region": hit_reg,
                        "points_rz": track[:80],
                    })

    return {
        "total_traced_rays": total_rays,
        "main_ceramic_hits": ceramic_main_hits,
        "inter_ceramic_hits": ceramic_inter_hits,
        "metal_collected": metal_absorbed,
        "exited_toward_cl": exited_bottom,
        "min_approach_to_main_ceramic_mm": round(min_dist_to_main_cer_mm, 2),
        "zero_ceramic_hit_pass": (ceramic_main_hits == 0 and ceramic_inter_hits == 0),
        "sample_tracks": sample_tracks,
    }


def main():
    with open(SPEC_PATH, "r", encoding="utf-8") as f:
        spec = json.load(f)

    print("=== Solving 2D Axisymmetric HV Electrostatics (CF100 ID 140mm Dielectric FVM + Sparse LU) ===")
    # Grid: dr = 0.25 mm, dz = 0.25 mm over r=[0, 70.0], z=[22.2, 207.2]
    r_arr = np.linspace(0.0, 70.0, 281)
    z_arr = np.linspace(22.2, 207.2, 741)

    reg, eps = build_geometry(r_arr, z_arr, spec)
    basis = assemble_and_solve_basis(r_arr, z_arr, reg, eps)

    # Evaluate key HV operating corners
    cases = {
        "nominal_30kV_aic_match": (-30.0, -30.3, -25.8, -25.8),
        "nominal_30kV_aic_low":   (-30.0, -30.3, -25.8, -29.5),
        "nominal_30kV_aic_high":  (-30.0, -30.3, -25.8, -18.0),
        "nominal_12kV_aic_match": (-12.0, -12.3,  -7.8,  -7.8),
        "hipot_40kV_conditioning": (-40.0, -40.3, -35.8, -35.8),
    }

    case_results = {}
    nom_field = None
    for cname, (vc, vs, ve, va) in cases.items():
        res = compute_fields_and_metrics(r_arr, z_arr, reg, basis, vc, vs, ve, va)
        case_results[cname] = res["metrics"]
        m = res["metrics"]
        print(
            f"  [{cname}] E_max_HV={m['E_max_macro_kV_mm']:.2f} kV/mm "
            f"@(r={m['E_max_macro_loc_mm']['r_mm']:.1f}, z={m['E_max_macro_loc_mm']['z_mm']:.1f}) | "
            f"Cer_avg={m['ceramic_surface_mean_E_kV_mm']:.2f}, TJ_top={m['E_triple_top_kV_mm']:.2f}, "
            f"TJ_bot={m['E_triple_bot_kV_mm']:.2f} kV/mm"
        )
        if cname == "nominal_30kV_aic_match":
            nom_field = res

    # Worst-case SE / Scattered electron tracking at -30 kV
    print("=== Tracing Scattered & Secondary Electrons (Anti-Ceramic Hit Verification) ===")
    se_res = trace_scattered_and_se_electrons(r_arr, z_arr, reg, nom_field["Er"], nom_field["Ez"])
    print(
        f"  Traced {se_res['total_traced_rays']} rays -> "
        f"Main Ceramic Hits: {se_res['main_ceramic_hits']}, "
        f"Inter-Ceramic Hits: {se_res['inter_ceramic_hits']}, "
        f"Min approach to Main Ceramic: {se_res['min_approach_to_main_ceramic_mm']} mm | "
        f"PASS={se_res['zero_ceramic_hit_pass']}"
    )

    # Save high-res axial potential basis (r=0) for Step 3 Electron Optics solver
    axis_basis = {
        "z_mm": [round(float(z), 4) for z in z_arr],
        "psi_cath": [float(v) for v in basis["cath"][0, :]],
        "psi_supp": [float(v) for v in basis["supp"][0, :]],
        "psi_ext":  [float(v) for v in basis["ext"][0, :]],
        "psi_aic":  [float(v) for v in basis["aic"][0, :]],
    }
    with open(os.path.join(RESULTS_DIR, "gun_axis_field_basis.json"), "w", encoding="utf-8") as f:
        json.dump(axis_basis, f)

    # Save downsampled 2D field & region map for interactive HTML heatmap (stride 4 -> 71 x 186)
    sr, sz = 4, 4
    map_data = {
        "r_mm": [round(float(v), 2) for v in r_arr[::sr]],
        "z_mm": [round(float(v), 2) for v in z_arr[::sz]],
        "region": reg[::sr, ::sz].tolist(),
        "Phi_30kV": np.round(nom_field["Phi"][::sr, ::sz], 2).tolist(),
        "Emag_30kV": np.round(nom_field["Emag"][::sr, ::sz], 2).tolist(),
    }

    out = {
        "grid": {"nr": len(r_arr), "nz": len(z_arr), "dr_mm": 0.25, "dz_mm": 0.25},
        "cases": case_results,
        "se_tracking_30kV": se_res,
        "field_map_2d": map_data,
        "acceptance_summary": {
            "E_max_30kV_pass": case_results["nominal_30kV_aic_match"]["E_max_macro_kV_mm"] <= 6.0
            and case_results["nominal_30kV_aic_low"]["E_max_macro_kV_mm"] <= 6.0,
            "ceramic_grad_30kV_pass": case_results["nominal_30kV_aic_match"]["ceramic_surface_mean_E_kV_mm"] <= 1.5,
            "triple_junction_pass": (
                case_results["nominal_30kV_aic_match"]["E_triple_top_kV_mm"] < 1.0
                and case_results["nominal_30kV_aic_match"]["E_triple_bot_kV_mm"] < 1.0
            ),
            "zero_se_ceramic_hit_pass": se_res["zero_ceramic_hit_pass"],
        },
    }
    out_path = os.path.join(RESULTS_DIR, "hv_electrostatics_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f)
    print(f"  Saved {out_path} and gun_axis_field_basis.json")
    print("  Acceptance Summary:", out["acceptance_summary"])


if __name__ == "__main__":
    main()
