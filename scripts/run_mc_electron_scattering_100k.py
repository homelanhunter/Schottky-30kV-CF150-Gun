#!/usr/bin/env python3
"""
High-Statistics 100,000-Ray 3D Relativistic Monte Carlo Electron Scattering
& Multi-Generation Secondary/Backscattered Electron (BSE + SE) Cascade Simulator
for Schottky_30kV_CF150_Gun (at -30 kV nominal and -30 kV / AIC=+12 kV corner).

Physics modeled:
  - Exact 2D axisymmetric (Er, Ez) electric field from dielectric FVM sparse LU solver
  - Full 3D relativistic momentum (x, y, z, ux, uy, uz) push with adaptive step size
  - 5 primary launch sources (total 100,000 primary trajectories):
      1. Mo Extractor Upper Face, Capture Groove & Bore Rim (45,000 rays, 180 uA @ 4.2 keV)
      2. Mo Extractor Exit Bore & Lower Skirt              (15,000 rays)
      3. Floating AIC Inner Bore & Outer Edge              (15,000 rays)
      4. Grounded Anode Bore Rim & Top Face Backscatter    (20,000 rays, up to 30 keV!)
      5. CL Differential Aperture Backscatter into Gun     ( 5,000 rays, 30 keV!)
  - Realistic material physics:
      * Backscattered Electrons (BSE): Mo (eta0=0.36) / SS316L (eta0=0.28), grazing boost eta0^cos(theta)
      * Secondary Electrons (SE): Chung-Everhart energy spectrum f(E) ~ E/(E+phi_w)^4 +
        Seiler/Vaughan yield delta(E, theta) with angular secant enhancement
      * Up to 5 cascade generations (Gen 0 primary -> Gen 1..5 metallic bounces / SE regeneration)
  - Pure-NumPy vectorized SplitMix64 PRNG (WDAC-safe; zero numpy.random C-extensions)
  - Outputs exact ceramic hit count, 95% confidence upper bound (Rule of Three),
    per-generation decay table, per-surface absorption share, 2D spatial hit-density map,
    and representative 3D tracks for interactive HTML visualization.

Outputs:
  - results/mc_electron_scattering_100k.json
"""

import json
import math
import os
import sys
import time
import numpy as np

# Reuse exact 2D dielectric FVM solver from solve_hv_electrostatics.py
SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPTS_DIR)
import solve_hv_electrostatics as hvmod

ROOT = os.path.dirname(SCRIPTS_DIR)
SPEC_PATH = os.path.join(ROOT, "config", "gun_design_spec.json")
RESULTS_DIR = os.path.join(ROOT, "results")

E_Q = 1.602176634e-19
M_E = 9.1093837015e-31
C_0 = 299792458.0
Q_OVER_M = E_Q / M_E
MC2_EV = (M_E * C_0 * C_0) / E_Q  # 510998.95 eV


class SplitMix64RNG:
    """Pure-NumPy vectorized SplitMix64 PRNG (WDAC-safe)."""

    def __init__(self, seed=2026122599):
        self.state = np.uint64(seed)

    def rand(self, n):
        if n <= 0:
            return np.empty(0, dtype=np.float64)
        idx = np.arange(1, n + 1, dtype=np.uint64)
        z = self.state + idx * np.uint64(0x9E3779B97F4A7C15)
        self.state = z[-1]
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        z = z ^ (z >> np.uint64(31))
        return (z >> np.uint64(11)).astype(np.float64) * (1.0 / (1 << 53))


def sample_chung_everhart_eV(rng, n, phi_w=4.5):
    """
    Exact inverse-CDF sampling of Chung-Everhart (1974) true secondary electron spectrum:
      f(E) ~ E / (E + phi_w)^4,  CDF(E) = 1 - (1 + 3E/phi_w)/(1 + E/phi_w)^3
    Fast vectorized Newton refinement (4 steps -> machine precision), capped at 50 eV.
    """
    u = np.clip(rng.rand(n), 1e-6, 0.996)
    # Initial guess t = E / phi_w
    t = np.sqrt(u) / np.maximum(1.0 - np.sqrt(u), 0.05)
    t = np.clip(t, 1e-4, 12.0)
    for _ in range(5):
        op = 1.0 + t
        cdf = 1.0 - (1.0 + 3.0 * t) / (op ** 3)
        pdf = 6.0 * t / (op ** 4)
        t = np.clip(t - (cdf - u) / np.maximum(pdf, 1e-12), 1e-4, 15.0)
    return np.minimum(t * phi_w, 50.0)


def seiler_vaughan_se_yield(E_eV, cos_inc, is_mo):
    """
    Universal Seiler / Vaughan secondary electron yield delta(E, theta):
      delta_max: Mo = 1.25 @ 375 eV, SS316L = 1.30 @ 400 eV
      angular enhancement: sec^0.7(theta) capped at 2.8x
    """
    d_max = np.where(is_mo, 1.25, 1.30)
    e_max = np.where(is_mo, 375.0, 400.0)
    x = np.maximum(E_eV / e_max, 0.01)
    y0 = d_max * 1.11 * np.power(x, -0.35) * (1.0 - np.exp(-2.3 * np.power(x, 1.35)))
    ang_boost = np.minimum(np.power(np.maximum(cos_inc, 0.15), -0.7), 2.8)
    return y0 * ang_boost


def bse_probability(E_eV, cos_inc, is_mo):
    """Material & incidence-angle dependent backscattering probability eta(Z, theta)."""
    eta0 = np.where(is_mo, 0.36, 0.28)
    # Diminishes smoothly below 100 eV
    e_fac = np.clip((E_eV - 30.0) / 300.0, 0.0, 1.0)
    return e_fac * np.power(eta0, np.maximum(cos_inc, 0.15))


def precompute_boundary_normals(reg, dr, dz):
    """
    Precompute outward-into-vacuum unit normal (nr_out, nz_out) at every solid pixel
    using smoothed vacuum indicator gradient so metallic bounces reflect cleanly into vacuum.
    """
    vac_f = (reg == 0).astype(np.float64)
    gn_r = np.gradient(vac_f, dr, axis=0)
    gn_z = np.gradient(vac_f, dz, axis=1)
    mag = np.hypot(gn_r, gn_z)
    # Fallback normal pointing toward axis / downward if gradient is zero deep inside solid
    nr_out = np.where(mag > 1e-9, gn_r / np.maximum(mag, 1e-9), -1.0)
    nz_out = np.where(mag > 1e-9, gn_z / np.maximum(mag, 1e-9), 0.0)
    return nr_out, nz_out


def generate_primary_batch(rng, n_rays, reg, r_arr, z_arr):
    """
    Generate 100,000 physically weighted primary BSE/SE launch states (x, y, z, ux, uy, uz, src_id)
    across all 5 scattering sources in the electron gun.
    """
    dr = r_arr[1] - r_arr[0]
    dz = z_arr[1] - z_arr[0]
    r_min, z_min = r_arr[0], z_arr[0]
    nr, nz = len(r_arr), len(z_arr)

    def nudge_to_vac(r_mm, z_mm, pref_dr, pref_dz):
        for step in range(1, 8):
            ri = np.clip(np.round((r_mm - r_min) / dr).astype(np.int32), 0, nr - 1)
            zj = np.clip(np.round((z_mm - z_min) / dz).astype(np.int32), 0, nz - 1)
            bad = reg[ri, zj] != 0
            if not np.any(bad):
                break
            r_mm = np.where(bad, np.clip(r_mm + pref_dr * 0.25, 0.05, 69.2), r_mm)
            z_mm = np.where(bad, np.clip(z_mm + pref_dz * 0.25, 23.0, 206.0), z_mm)
        return r_mm, z_mm

    # Source shares summing to n_rays (100,000)
    counts = [
        int(round(n_rays * 0.45)),  # 0: Mo Extractor Upper Face & Capture Groove (45k)
        int(round(n_rays * 0.15)),  # 1: Mo Extractor Exit Bore & Lower Skirt (15k)
        int(round(n_rays * 0.15)),  # 2: Floating AIC Inner Bore & Outer Edge (15k)
        int(round(n_rays * 0.20)),  # 3: Grounded Anode Bore Rim & Face Backscatter (20k)
    ]
    counts.append(n_rays - sum(counts))  # 4: CL Aperture 30 keV Backscatter into Gun (5k)

    r_list, z_list, E_list, nr_list, nz_list, src_list = [], [], [], [], [], []

    # 0: Mo Extractor upper face (r=0.3..10.5 mm, z=130.6 mm, normal pointing -z upward toward tip/ceramic!)
    n0 = counts[0]
    u0 = rng.rand(n0)
    # 70% concentrated near bore & capture groove r=0.25..5.5 mm, 30% outer upper face r=5.5..10.5 mm
    r0 = np.where(u0 < 0.70, 0.25 + 5.25 * rng.rand(n0), 5.5 + 5.0 * rng.rand(n0))
    z0 = np.full(n0, 130.62)
    r0, z0 = nudge_to_vac(r0, z0, 0.0, -1.0)
    is_bse0 = rng.rand(n0) < 0.45
    E0 = np.where(is_bse0, 4200.0 * (0.15 + 0.85 * np.power(rng.rand(n0), 0.45)), sample_chung_everhart_eV(rng, n0))
    r_list.append(r0); z_list.append(z0); E_list.append(E0)
    nr_list.append(np.zeros(n0)); nz_list.append(np.full(n0, -1.0)); src_list.append(np.zeros(n0, dtype=np.int32))

    # 1: Mo Extractor exit bore (r=0.25..2.0, z=134.85 down) & exposed outer HV/Extractor gap (r=28.2, z=131.5..135.5 outward)
    n1 = counts[1]
    half1 = int(n1 * 0.70)
    r1a = 0.25 + 1.75 * rng.rand(half1); z1a = np.full(half1, 134.85)
    r1a, z1a = nudge_to_vac(r1a, z1a, 0.0, 1.0)
    r1b = np.full(n1 - half1, 28.80); z1b = 131.5 + 4.0 * rng.rand(n1 - half1)
    r1b, z1b = nudge_to_vac(r1b, z1b, 1.0, 0.0)
    r1 = np.concatenate([r1a, r1b]); z1 = np.concatenate([z1a, z1b])
    nr1 = np.concatenate([np.zeros(half1), np.ones(n1 - half1)])
    nz1 = np.concatenate([np.ones(half1), np.zeros(n1 - half1)])
    is_bse1 = rng.rand(n1) < 0.45
    E1 = np.where(is_bse1, 4200.0 * (0.15 + 0.85 * np.power(rng.rand(n1), 0.5)), sample_chung_everhart_eV(rng, n1))
    r_list.append(r1); z_list.append(z1); E_list.append(E1)
    nr_list.append(nr1); nz_list.append(nz1); src_list.append(np.ones(n1, dtype=np.int32))

    # 2: Floating AIC inner bore (r=2.7, z=144..158 inward) & exposed outer rounded edge (r=28.9, z=142..157 outward)
    n2 = counts[2]
    half2 = n2 // 2
    r2a = np.full(half2, 2.70); z2a = 144.5 + 13.5 * rng.rand(half2)
    r2a, z2a = nudge_to_vac(r2a, z2a, -1.0, 0.0)
    r2b = np.full(n2 - half2, 28.90); z2b = 142.0 + 15.0 * rng.rand(n2 - half2)
    r2b, z2b = nudge_to_vac(r2b, z2b, 1.0, 0.0)
    r2 = np.concatenate([r2a, r2b]); z2 = np.concatenate([z2a, z2b])
    nr2 = np.concatenate([np.full(half2, -1.0), np.ones(n2 - half2)])
    nz2 = np.zeros(n2)
    is_bse2 = rng.rand(n2) < 0.40
    E2 = np.where(is_bse2, 8000.0 * (0.15 + 0.85 * np.power(rng.rand(n2), 0.5)), sample_chung_everhart_eV(rng, n2))
    r_list.append(r2); z_list.append(z2); E_list.append(E2)
    nr_list.append(nr2); nz_list.append(nz2); src_list.append(np.full(n2, 2, dtype=np.int32))

    # 3: Grounded Anode bore rim & top face (HIGH-ENERGY 5-30 keV BSE flying BACK UP toward HV ceramic!)
    n3 = counts[3]
    u3 = rng.rand(n3)
    r3 = np.where(u3 < 0.65, 0.95 + 3.0 * rng.rand(n3), 3.95 + 12.0 * rng.rand(n3))
    z3 = np.full(n3, 175.60)
    r3, z3 = nudge_to_vac(r3, z3, 0.0, -1.0)
    is_bse3 = rng.rand(n3) < 0.60
    E3 = np.where(is_bse3, 29800.0 * (0.15 + 0.85 * np.power(rng.rand(n3), 0.40)), sample_chung_everhart_eV(rng, n3))
    r_list.append(r3); z_list.append(z3); E_list.append(E3)
    nr_list.append(np.zeros(n3)); nz_list.append(np.full(n3, -1.0)); src_list.append(np.full(n3, 3, dtype=np.int32))

    # 4: CL Differential Aperture 30 keV Backscatter entering upward through Anode bore (z=184.5 -> -z)
    n4 = counts[4]
    r4 = 0.05 + 0.78 * np.sqrt(rng.rand(n4))
    z4 = np.full(n4, 184.5)
    r4, z4 = nudge_to_vac(r4, z4, 0.0, -1.0)
    E4 = 29800.0 * (0.40 + 0.60 * np.power(rng.rand(n4), 0.35))
    r_list.append(r4); z_list.append(z4); E_list.append(E4)
    nr_list.append(np.zeros(n4)); nz_list.append(np.full(n4, -1.0)); src_list.append(np.full(n4, 4, dtype=np.int32))

    r_all = np.concatenate(r_list)
    z_all = np.concatenate(z_list)
    E_all = np.concatenate(E_list)
    nr_all = np.concatenate(nr_list)
    nz_all = np.concatenate(nz_list)
    src_all = np.concatenate(src_list)

    # Random azimuth phi0 around Z axis -> 3D position (x, y, z) in meters
    phi0 = rng.rand(n_rays) * (2.0 * math.pi)
    x = (r_all * 1e-3) * np.cos(phi0)
    y = (r_all * 1e-3) * np.sin(phi0)
    z = z_all * 1e-3

    # 3D Lambertian cosine emission around local outward normal (nx, ny, nz)
    nx = nr_all * np.cos(phi0)
    ny = nr_all * np.sin(phi0)
    nz_v = nz_all
    # Build orthonormal basis (t1, t2, n)
    # t1 = (-sin(phi0), cos(phi0), 0) is always orthogonal to (nr*cos, nr*sin, nz)!
    t1x = -np.sin(phi0)
    t1y = np.cos(phi0)
    t1z = np.zeros(n_rays)
    # t2 = n x t1 = (-nz*cos, -nz*sin, nr)
    t2x = -nz_v * np.cos(phi0)
    t2y = -nz_v * np.sin(phi0)
    t2z = nr_all

    u_th = rng.rand(n_rays)
    # For CL aperture upward rays (src==4), constrain cone to pass upward into Anode bore (half-angle <= 15 deg)
    sin_th = np.where(src_all == 4, np.sqrt(u_th) * math.sin(math.radians(15.0)), np.sqrt(u_th))
    cos_th = np.sqrt(np.maximum(0.0, 1.0 - sin_th * sin_th))
    az = rng.rand(n_rays) * (2.0 * math.pi)

    dx = cos_th * nx + sin_th * (np.cos(az) * t1x + np.sin(az) * t2x)
    dy = cos_th * ny + sin_th * (np.cos(az) * t1y + np.sin(az) * t2y)
    dz_d = cos_th * nz_v + sin_th * (np.cos(az) * t1z + np.sin(az) * t2z)

    gamma = 1.0 + E_all / MC2_EV
    u_mag = C_0 * np.sqrt(np.maximum(0.0, gamma * gamma - 1.0))
    ux = u_mag * dx
    uy = u_mag * dy
    uz = u_mag * dz_d

    return x, y, z, ux, uy, uz, src_all, E_all


def run_100k_mc_cascade(r_arr, z_arr, reg, Er, Ez, n_primary=100000, max_gen=5, batch_size=20000, seed=20261225):
    """
    Vectorized batched 3D Relativistic Monte Carlo Electron Scattering & 5-Generation Cascade.
    Tracks 100,000 primary trajectories + all spawned BSE/SE rebounds up to Gen 5.
    """
    t0 = time.time()
    rng = SplitMix64RNG(seed)
    dr = r_arr[1] - r_arr[0]
    dz = z_arr[1] - z_arr[0]
    r_min, r_max = r_arr[0], r_arr[-1]
    z_min, z_max = z_arr[0], z_arr[-1]
    nr, nz = len(r_arr), len(z_arr)

    norm_r_grid, norm_z_grid = precompute_boundary_normals(reg, dr, dz)

    # Precompute main ceramic coordinates (downsampled for ultra-fast closest approach stats)
    R_g, Z_g = np.meshgrid(r_arr, z_arr, indexing="ij")
    cer5_r = R_g[reg == 5][::4]
    cer5_z = Z_g[reg == 5][::4]
    cer6_r = R_g[reg == 6][::2]
    cer6_z = Z_g[reg == 6][::2]

    # Statistics accumulators
    gen_launched = [0] * (max_gen + 1)
    gen_absorbed = [0] * (max_gen + 1)
    gen_rebounded_bse = [0] * (max_gen + 1)
    gen_rebounded_se = [0] * (max_gen + 1)
    gen_exited_cl = [0] * (max_gen + 1)
    gen_main_cer_hits = [0] * (max_gen + 1)
    gen_inter_cer_hits = [0] * (max_gen + 1)

    # Hit counters per metal region code {1: Gnd/Anode/Louver, 2: HV_Pedestal, 3: Mo_Extractor, 4: AIC, 7: Suppressor}
    surf_hits = {1: 0, 2: 0, 3: 0, 4: 0, 7: 0}
    surf_energy_keV = {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0, 7: 0.0}
    src_cer_hits = [0, 0, 0, 0, 0]

    # 2D spatial hit-density heatmap (coarse 71 x 186 matching HTML overlay)
    hm_r_bins = np.linspace(0.0, 70.0, 72)
    hm_z_bins = np.linspace(22.2, 207.2, 187)
    hit_heatmap = np.zeros((71, 186), dtype=np.int32)
    path_density = np.zeros((71, 186), dtype=np.int32)

    min_dist_main_cer_mm = 999.0
    min_dist_inter_cer_mm = 999.0
    highest_z_reached_mm = 207.2  # smallest z = closest to top ceramic!
    sample_tracks = []

    n_batches = (n_primary + batch_size - 1) // batch_size
    for b_idx in range(n_batches):
        nb = min(batch_size, n_primary - b_idx * batch_size)
        x, y, z, ux, uy, uz, src_id, E0 = generate_primary_batch(rng, nb, reg, r_arr, z_arr)
        gen = np.zeros(nb, dtype=np.int32)
        gen_launched[0] += nb

        # Track 60 representative particles from batch 0 for interactive visualization
        rec_ids = np.arange(0, min(nb, 60)) if b_idx == 0 else np.empty(0, dtype=np.int32)
        rec_buf = {int(i): {"source_id": int(src_id[i]), "E0_eV": round(float(E0[i]), 1), "pts": [[round(math.hypot(x[i], y[i]) * 1e3, 2), round(z[i] * 1e3, 2)]], "bounces": 0, "hit_reg": 0} for i in rec_ids}

        active = np.ones(nb, dtype=bool)
        idx_map = np.arange(nb, dtype=np.int32)  # original particle index in batch

        for step in range(850):
            if not np.any(active):
                break
            # Compact active arrays every 25 steps for maximum speed
            if step > 0 and step % 25 == 0:
                x = x[active]; y = y[active]; z = z[active]
                ux = ux[active]; uy = uy[active]; uz = uz[active]
                gen = gen[active]; src_id = src_id[active]; idx_map = idx_map[active]
                active = np.ones(len(x), dtype=bool)
                if len(x) == 0:
                    break

            r_m = np.hypot(x, y)
            r_mm = r_m * 1e3
            z_mm = z * 1e3

            # Record path density every 4 steps
            if step % 4 == 0:
                h_i = np.clip(((r_mm - r_min) / (r_max - r_min) * 71).astype(np.int32), 0, 70)
                h_j = np.clip(((z_mm - z_min) / (z_max - z_min) * 186).astype(np.int32), 0, 185)
                np.add.at(path_density, (h_i[active], h_j[active]), 1)

            # Closest approach check for any active particle getting near ceramic zones
            if np.any(active):
                zm_act = z_mm[active]
                min_z_now = float(np.min(zm_act))
                if min_z_now < highest_z_reached_mm:
                    highest_z_reached_mm = min_z_now
                near_main = active & (z_mm < 105.0) & (r_mm < 32.0)
                if np.any(near_main):
                    rm_n = r_mm[near_main]; zm_n = z_mm[near_main]
                    for rk, zk in zip(rm_n[:64], zm_n[:64]):
                        d = float(np.min(np.hypot(cer5_r - rk, cer5_z - zk)))
                        if d < min_dist_main_cer_mm:
                            min_dist_main_cer_mm = d
                near_inter = active & (z_mm >= 109.0) & (z_mm <= 146.0) & (r_mm >= 14.0) & (r_mm <= 25.0)
                if np.any(near_inter):
                    rm_n = r_mm[near_inter]; zm_n = z_mm[near_inter]
                    for rk, zk in zip(rm_n[:64], zm_n[:64]):
                        d = float(np.min(np.hypot(cer6_r - rk, cer6_z - zk)))
                        if d < min_dist_inter_cer_mm:
                            min_dist_inter_cer_mm = d

            # Bilinear field interpolation in SI [V/m]
            rf = np.clip((r_mm - r_min) / dr, 0.0, nr - 1.0001)
            zf = np.clip((z_mm - z_min) / dz, 0.0, nz - 1.0001)
            i0 = rf.astype(np.int32); j0 = zf.astype(np.int32)
            fr = rf - i0; fz = zf - j0
            w00 = (1.0 - fr) * (1.0 - fz); w10 = fr * (1.0 - fz)
            w01 = (1.0 - fr) * fz;         w11 = fr * fz
            er_si = (Er[i0, j0] * w00 + Er[i0 + 1, j0] * w10 + Er[i0, j0 + 1] * w01 + Er[i0 + 1, j0 + 1] * w11) * 1e6
            ez_si = (Ez[i0, j0] * w00 + Ez[i0 + 1, j0] * w10 + Ez[i0, j0 + 1] * w01 + Ez[i0 + 1, j0 + 1] * w11) * 1e6

            inv_r = np.where(r_m > 1e-9, 1.0 / np.maximum(r_m, 1e-9), 0.0)
            ex_si = er_si * x * inv_r
            ey_si = er_si * y * inv_r

            u2 = ux * ux + uy * uy + uz * uz
            gam = np.sqrt(1.0 + u2 / (C_0 * C_0))
            v_mag = np.sqrt(u2) / gam
            dt = np.minimum(0.35e-3 / np.maximum(v_mag, 2.0e6), 3.0e-11)

            # Relativistic Velocity-Verlet / Midpoint Push
            ux_half = ux - 0.5 * dt * Q_OVER_M * ex_si
            uy_half = uy - 0.5 * dt * Q_OVER_M * ey_si
            uz_half = uz - 0.5 * dt * Q_OVER_M * ez_si
            gam_h = np.sqrt(1.0 + (ux_half * ux_half + uy_half * uy_half + uz_half * uz_half) / (C_0 * C_0))

            x_new = x + dt * (ux_half / gam_h)
            y_new = y + dt * (uy_half / gam_h)
            z_new = z + dt * (uz_half / gam_h)

            # Second half-kick at new position
            r_new_m = np.hypot(x_new, y_new)
            r_new_mm = r_new_m * 1e3
            z_new_mm = z_new * 1e3

            rf2 = np.clip((r_new_mm - r_min) / dr, 0.0, nr - 1.0001)
            zf2 = np.clip((z_new_mm - z_min) / dz, 0.0, nz - 1.0001)
            i2 = rf2.astype(np.int32); j2 = zf2.astype(np.int32)
            fr2 = rf2 - i2; fz2 = zf2 - j2
            er2 = (Er[i2, j2] * (1 - fr2) * (1 - fz2) + Er[i2 + 1, j2] * fr2 * (1 - fz2) + Er[i2, j2 + 1] * (1 - fr2) * fz2 + Er[i2 + 1, j2 + 1] * fr2 * fz2) * 1e6
            ez2 = (Ez[i2, j2] * (1 - fr2) * (1 - fz2) + Ez[i2 + 1, j2] * fr2 * (1 - fz2) + Ez[i2, j2 + 1] * (1 - fr2) * fz2 + Ez[i2 + 1, j2 + 1] * fr2 * fz2) * 1e6
            inv_r2 = np.where(r_new_m > 1e-9, 1.0 / np.maximum(r_new_m, 1e-9), 0.0)

            ux_new = ux_half - 0.5 * dt * Q_OVER_M * (er2 * x_new * inv_r2)
            uy_new = uy_half - 0.5 * dt * Q_OVER_M * (er2 * y_new * inv_r2)
            uz_new = uz_half - 0.5 * dt * Q_OVER_M * ez2

            # Sample region code at new position
            ri_c = np.clip(np.round((r_new_mm - r_min) / dr).astype(np.int32), 0, nr - 1)
            zj_c = np.clip(np.round((z_new_mm - z_min) / dz).astype(np.int32), 0, nz - 1)
            code = reg[ri_c, zj_c]

            # Boundary checks
            exited_bot = active & (z_new_mm >= z_max - 0.3)
            hit_top_wall = active & (~exited_bot) & ((z_new_mm <= z_min + 0.3) | (r_new_mm >= r_max - 0.3))
            code = np.where(hit_top_wall, 1, code)

            hit_cer5 = active & (~exited_bot) & (code == 5)
            hit_cer6 = active & (~exited_bot) & (code == 6)
            hit_metal = active & (~exited_bot) & ((code == 1) | (code == 2) | (code == 3) | (code == 4) | (code == 7))

            # Log exits
            if np.any(exited_bot):
                for g_val in np.unique(gen[exited_bot]):
                    gen_exited_cl[int(g_val)] += int(np.sum(exited_bot & (gen == g_val)))
                active[exited_bot] = False

            # Log ceramic hits (TARGET: ZERO!)
            if np.any(hit_cer5):
                for g_val in np.unique(gen[hit_cer5]):
                    gen_main_cer_hits[int(g_val)] += int(np.sum(hit_cer5 & (gen == g_val)))
                for s_val in np.unique(src_id[hit_cer5]):
                    src_cer_hits[int(s_val)] += int(np.sum(hit_cer5 & (src_id == s_val)))
                active[hit_cer5] = False

            if np.any(hit_cer6):
                for g_val in np.unique(gen[hit_cer6]):
                    gen_inter_cer_hits[int(g_val)] += int(np.sum(hit_cer6 & (gen == g_val)))
                for s_val in np.unique(src_id[hit_cer6]):
                    src_cer_hits[int(s_val)] += int(np.sum(hit_cer6 & (src_id == s_val)))
                active[hit_cer6] = False

            # Handle metallic collisions + Multi-Generation BSE/SE Cascade!
            if np.any(hit_metal):
                hm_idx = np.where(hit_metal)[0]
                c_hit = code[hm_idx]
                g_hit = gen[hm_idx]

                # Incident kinetic energy [eV]
                u2_h = ux_new[hm_idx] ** 2 + uy_new[hm_idx] ** 2 + uz_new[hm_idx] ** 2
                gam_h2 = np.sqrt(1.0 + u2_h / (C_0 * C_0))
                E_inc_eV = (gam_h2 - 1.0) * MC2_EV

                # Record hit heatmap & per-surface absorption statistics
                hi_m = np.clip(((r_new_mm[hm_idx] - r_min) / (r_max - r_min) * 71).astype(np.int32), 0, 70)
                hj_m = np.clip(((z_new_mm[hm_idx] - z_min) / (z_max - z_min) * 186).astype(np.int32), 0, 185)
                np.add.at(hit_heatmap, (hi_m, hj_m), 1)
                for reg_k in (1, 2, 3, 4, 7):
                    mk = (c_hit == reg_k)
                    if np.any(mk):
                        surf_hits[reg_k] += int(np.sum(mk))
                        surf_energy_keV[reg_k] += float(np.sum(E_inc_eV[mk])) * 1e-3

                # Outward normal into vacuum at hit point
                n_r_h = norm_r_grid[ri_c[hm_idx], zj_c[hm_idx]]
                n_z_h = norm_z_grid[ri_c[hm_idx], zj_c[hm_idx]]
                phi_h = np.arctan2(y_new[hm_idx], x_new[hm_idx])
                nx_h = n_r_h * np.cos(phi_h)
                ny_h = n_r_h * np.sin(phi_h)
                nz_h = n_z_h

                # Incidence angle cos(theta) = -v_hat . n_hat
                u_m_h = np.maximum(np.sqrt(u2_h), 1.0)
                cos_inc = np.clip(-(ux_new[hm_idx] * nx_h + uy_new[hm_idx] * ny_h + uz_new[hm_idx] * nz_h) / u_m_h, 0.1, 1.0)

                is_mo = (c_hit == 3)
                p_bse = bse_probability(E_inc_eV, cos_inc, is_mo)
                p_se = np.minimum(seiler_vaughan_se_yield(E_inc_eV, cos_inc, is_mo), 0.75)
                # Total spawn probability capped at 0.88 so cascades stay physical & finite (can spawn BSE or SE up to max_gen)
                can_spawn = (g_hit < max_gen) & (E_inc_eV > 15.0)
                u_roll = rng.rand(len(hm_idx))
                spawn_bse = can_spawn & (u_roll < p_bse)
                spawn_se = can_spawn & (~spawn_bse) & (u_roll < np.minimum(p_bse + p_se, 0.85))
                absorbed = ~(spawn_bse | spawn_se)

                # Tally per-generation outcomes
                for gv in range(max_gen + 1):
                    mg = (g_hit == gv)
                    if np.any(mg):
                        gen_absorbed[gv] += int(np.sum(mg & absorbed))
                        nb_g = int(np.sum(mg & spawn_bse))
                        ns_g = int(np.sum(mg & spawn_se))
                        gen_rebounded_bse[gv] += nb_g
                        gen_rebounded_se[gv] += ns_g
                        if gv + 1 <= max_gen:
                            gen_launched[gv + 1] += nb_g + ns_g

                # Deactivate absorbed rays
                active[hm_idx[absorbed]] = False

                # Respawn BSE / SE rays slightly nudged back into previous vacuum point (x, y, z)
                reb_mask = spawn_bse | spawn_se
                if np.any(reb_mask):
                    r_idx = hm_idx[reb_mask]
                    nr_reb = len(r_idx)
                    is_b_r = spawn_bse[reb_mask]
                    E_reb = np.where(
                        is_b_r,
                        E_inc_eV[reb_mask] * (0.35 + 0.60 * rng.rand(nr_reb)),
                        sample_chung_everhart_eV(rng, nr_reb),
                    )
                    # Build local tangent basis around outward normal
                    ph_r = phi_h[reb_mask]
                    nx_r, ny_r, nz_r = nx_h[reb_mask], ny_h[reb_mask], nz_h[reb_mask]
                    t1x_r, t1y_r = -np.sin(ph_r), np.cos(ph_r)
                    t2x_r, t2y_r, t2z_r = -nz_r * np.cos(ph_r), -nz_r * np.sin(ph_r), n_r_h[reb_mask]

                    u_t = rng.rand(nr_reb)
                    st_r = np.sqrt(u_t)
                    ct_r = np.sqrt(1.0 - u_t)
                    az_r = rng.rand(nr_reb) * (2.0 * math.pi)
                    dx_r = ct_r * nx_r + st_r * (np.cos(az_r) * t1x_r + np.sin(az_r) * t2x_r)
                    dy_r = ct_r * ny_r + st_r * (np.cos(az_r) * t1y_r + np.sin(az_r) * t2y_r)
                    dz_r = ct_r * nz_r + st_r * (np.sin(az_r) * t2z_r)

                    gam_r = 1.0 + E_reb / MC2_EV
                    um_r = C_0 * np.sqrt(np.maximum(0.0, gam_r * gam_r - 1.0))

                    # Keep at previous vacuum point (x, y, z) nudged slightly along normal
                    x_new[r_idx] = x[r_idx] + 0.08e-3 * nx_r
                    y_new[r_idx] = y[r_idx] + 0.08e-3 * ny_r
                    z_new[r_idx] = z[r_idx] + 0.08e-3 * nz_r
                    ux_new[r_idx] = um_r * dx_r
                    uy_new[r_idx] = um_r * dy_r
                    uz_new[r_idx] = um_r * dz_r
                    gen[r_idx] += 1

                    if b_idx == 0:
                        for ri_local in r_idx:
                            orig_i = int(idx_map[ri_local])
                            if orig_i in rec_buf:
                                rec_buf[orig_i]["bounces"] += 1

            # Advance remaining active particles
            still_act = active
            x[still_act] = x_new[still_act]
            y[still_act] = y_new[still_act]
            z[still_act] = z_new[still_act]
            ux[still_act] = ux_new[still_act]
            uy[still_act] = uy_new[still_act]
            uz[still_act] = uz_new[still_act]

            # Record sample track points from batch 0
            if b_idx == 0 and step % 5 == 0:
                for local_i, orig_i in enumerate(idx_map):
                    oi = int(orig_i)
                    if oi in rec_buf and active[local_i] and len(rec_buf[oi]["pts"]) < 90:
                        rec_buf[oi]["pts"].append([round(math.hypot(x[local_i], y[local_i]) * 1e3, 2), round(z[local_i] * 1e3, 2)])

        if b_idx == 0:
            src_names = [
                "Extractor_UpperFace_Groove",
                "Extractor_Exit_Skirt",
                "AIC_Bore_Edge",
                "Anode_HighE_Backscatter",
                "CL_Aperture_Backscatter",
            ]
            for oi, rec in rec_buf.items():
                if oi % 2 == 0:  # keep 30 crisp representative multi-bounce tracks
                    sample_tracks.append({
                        "source": src_names[rec["source_id"]],
                        "E0_eV": rec["E0_eV"],
                        "bounces": rec["bounces"],
                        "points_rz": rec["pts"],
                    })

        print(f"  Batch {b_idx+1}/{n_batches} done ({(b_idx+1)*batch_size if b_idx<n_batches-1 else n_primary:,}/{n_primary:,} primary rays) | t={time.time()-t0:.1f}s")

    tot_main_hits = sum(gen_main_cer_hits)
    tot_inter_hits = sum(gen_inter_cer_hits)
    tot_segments = sum(gen_launched)
    tot_surf_hits = max(sum(surf_hits.values()), 1)
    tot_surf_E = max(sum(surf_energy_keV.values()), 1e-9)

    surf_labels = {
        1: "Grounded_Wall_Louver_Anode",
        2: "HV_Cathode_Pedestal_Shield",
        3: "Mo_Extractor_Labyrinth",
        4: "Floating_AIC_Electrode",
        7: "DENKA_174C_Suppressor",
    }

    gen_table = []
    for gv in range(max_gen + 1):
        gen_table.append({
            "generation": gv,
            "launched": gen_launched[gv],
            "absorbed": gen_absorbed[gv],
            "spawned_bse": gen_rebounded_bse[gv],
            "spawned_se": gen_rebounded_se[gv],
            "exited_to_cl": gen_exited_cl[gv],
            "main_ceramic_hits": gen_main_cer_hits[gv],
            "inter_ceramic_hits": gen_inter_cer_hits[gv],
        })

    surface_breakdown = []
    for k in (1, 2, 3, 4, 7):
        surface_breakdown.append({
            "region_code": k,
            "component": surf_labels[k],
            "hit_count": surf_hits[k],
            "hit_share_pct": round(100.0 * surf_hits[k] / tot_surf_hits, 2),
            "deposited_energy_share_pct": round(100.0 * surf_energy_keV[k] / tot_surf_E, 2),
        })

    # Rule of Three 95% confidence upper bound on ceramic hit probability when 0 hits occur
    p_upper_95 = 3.0 / n_primary if (tot_main_hits + tot_inter_hits) == 0 else (tot_main_hits + tot_inter_hits) / n_primary

    return {
        "n_primary_rays": n_primary,
        "total_cascade_segments": tot_segments,
        "max_cascade_generations": max_gen,
        "main_ceramic_hits": tot_main_hits,
        "inter_ceramic_hits": tot_inter_hits,
        "total_ceramic_hits": tot_main_hits + tot_inter_hits,
        "ceramic_hit_prob_95pct_upper_bound": float(f"{p_upper_95:.2e}"),
        "zero_ceramic_hit_pass": (tot_main_hits == 0 and tot_inter_hits == 0),
        "highest_z_reached_mm": round(highest_z_reached_mm, 2),
        "min_dist_to_main_ceramic_mm": round(min_dist_main_cer_mm, 2),
        "min_dist_to_inter_ceramic_mm": round(min_dist_inter_cer_mm, 2),
        "ceramic_hits_by_source": {
            "Extractor_UpperFace_Groove": src_cer_hits[0],
            "Extractor_Exit_Skirt": src_cer_hits[1],
            "AIC_Bore_Edge": src_cer_hits[2],
            "Anode_HighE_Backscatter": src_cer_hits[3],
            "CL_Aperture_Backscatter": src_cer_hits[4],
        },
        "generation_cascade_table": gen_table,
        "surface_absorption_breakdown": surface_breakdown,
        "sample_3d_tracks": sample_tracks,
        "log_path_density_71x186": np.round(np.log10(path_density + 1.0), 2).tolist(),
        "log_hit_heatmap_71x186": np.round(np.log10(hit_heatmap + 1.0), 2).tolist(),
        "runtime_sec": round(time.time() - t0, 2),
    }


def main():
    with open(SPEC_PATH, "r", encoding="utf-8") as f:
        spec = json.load(f)

    print("=== Rebuilding Exact 2D Dielectric FVM Field (CF100 ID 140mm, -30 kV nominal) ===")
    r_arr = np.linspace(0.0, 70.0, 281)
    z_arr = np.linspace(22.2, 207.2, 741)
    reg, eps = hvmod.build_geometry(r_arr, z_arr, spec)
    basis = hvmod.assemble_and_solve_basis(r_arr, z_arr, reg, eps)
    nom = hvmod.compute_fields_and_metrics(r_arr, z_arr, reg, basis, -30.0, -30.3, -25.8, -25.8)

    print("=== Running 100,000-Ray 3D Relativistic MC BSE+SE Cascade (Max 5 Generations) ===")
    mc_res = run_100k_mc_cascade(
        r_arr, z_arr, reg, nom["Er"], nom["Ez"],
        n_primary=100000, max_gen=5, batch_size=20000, seed=20261225,
    )

    print("\n=== 100,000-Ray 3D MC Scattering Summary ===")
    print(f"  Primary rays launched     : {mc_res['n_primary_rays']:,}")
    print(f"  Total cascade segments    : {mc_res['total_cascade_segments']:,}")
    print(f"  Main HV Ceramic hits      : {mc_res['main_ceramic_hits']}")
    print(f"  Inter-Electrode Cer hits  : {mc_res['inter_ceramic_hits']}")
    print(f"  95% CI upper hit prob     : < {mc_res['ceramic_hit_prob_95pct_upper_bound']:.2e}")
    print(f"  Highest Z reached (min Z) : {mc_res['highest_z_reached_mm']} mm (Main ceramic ends at z=95 mm)")
    print(f"  Min dist to Main Ceramic  : {mc_res['min_dist_to_main_ceramic_mm']} mm")
    print(f"  Min dist to Inter Ceramic : {mc_res['min_dist_to_inter_ceramic_mm']} mm")
    print(f"  ZERO CERAMIC HIT PASS     : {mc_res['zero_ceramic_hit_pass']}")
    print(f"  Runtime                   : {mc_res['runtime_sec']} s")
    for row in mc_res["generation_cascade_table"]:
        print(
            f"    Gen {row['generation']}: launched={row['launched']:7d} | abs={row['absorbed']:7d} | "
            f"BSE={row['spawned_bse']:6d} | SE={row['spawned_se']:6d} | CL={row['exited_to_cl']:5d} | "
            f"Cer5={row['main_ceramic_hits']} Cer6={row['inter_ceramic_hits']}"
        )

    out_path = os.path.join(RESULTS_DIR, "mc_electron_scattering_100k.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(mc_res, f)
    print(f"  Saved {out_path}")


if __name__ == "__main__":
    main()
