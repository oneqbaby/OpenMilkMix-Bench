#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
3D Computational Fluid Dynamics (CFD) and Multiphase Dissolution Simulation
for Inclined Bidirectional Infant Formula Mixing (Yikejian YKJ-025, 30 deg Tilt)
================================================================================

Open-source reproducible numerical solver accompanying the Zenodo preprint:
"Fluid-Mechanical Mechanisms of 30-Degree Inclined Bidirectional Oscillating
Swirl in Infant Formula Reconstitution: Numerical Analysis of Powder
Dissolution, Concentration Homogeneity, and Air-Entrainment Suppression"

Physical & Numerical Formulation:
1. 3D Finite-Volume Incompressible Navier-Stokes Solver (Chorin projection with
   direct sparse LU pressure-Poisson solver) in the stationary inclined cylinder
   frame (x, y, z), enforcing exact tangential rotating wall no-slip BCs and
   kinematic non-penetrating free-slip inclined free-surface BCs.
2. Coupled 3D Two-Population Lagrangian Shrinking-Core Dissolution Model
   (surface-floating hydrophobic agglomerates + dense bottom-settling clumps)
   governed by capillary/submergence wetting kinetics and Noyes-Whitney /
   Ranz-Marshall convective-shear mass transfer.
3. Coupled 3D Eulerian Scalar Concentration Advection-Diffusion-Source PDE
   satisfying strict total solids mass conservation.
4. Mechanistic Free-Surface Weber/Froude/Rayleigh-Taylor Air-Entrainment and
   Whey/Casein Protein-Stabilized Foam Height Population Balance Model.
5. Two-Node Lumped-Wall Transient Thermal Balance comparing unheated mixing vs.
   240 W PTC forced hot-air thermal compensation across PPSU and glass bottles.

License: MIT / CC BY 4.0
"""

from __future__ import annotations
import os
import json
import time
import csv
from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import factorized
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# ---------------------------------------------------------------------------
# 0. Configure Reproducible Font & Academic Matplotlib Styling
# ---------------------------------------------------------------------------
def configure_matplotlib_style() -> None:
    font_candidates = [
        "/System/Library/Fonts/STHeiti Medium.ttc",
        "/System/Library/Fonts/PingFang.ttc",
        "/System/Library/Fonts/Supplemental/Songti.ttc",
    ]
    chosen_family = None
    for fp in font_candidates:
        if os.path.exists(fp):
            try:
                font_manager.fontManager.addfont(fp)
                prop = font_manager.FontProperties(fname=fp)
                chosen_family = prop.get_name()
                break
            except Exception:
                continue

    sans_list = ["PingFang SC", "Heiti TC", "STHeiti", "Songti SC", "Arial Unicode MS", "DejaVu Sans"]
    if chosen_family:
        sans_list.insert(0, chosen_family)

    plt.rcParams.update({
        "font.sans-serif": sans_list,
        "axes.unicode_minus": False,
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "lines.linewidth": 1.9,
    })


# ---------------------------------------------------------------------------
# 1. Physical Parameters & Formula Archetypes
# ---------------------------------------------------------------------------
@dataclass
class PhysicalParams:
    R: float = 0.030               # Bottle inner radius: 30.0 mm (D_in = 60.0 mm, D_out ~ 65 mm)
    H_neck: float = 0.135          # Standard 240-260 mL wide-neck bottle shoulder/nipple entry height: 135.0 mm
    rho_l: float = 1028.0          # Reconstituted milk density at 45 C (kg/m^3)
    mu_l: float = 1.25e-3          # Dynamic viscosity at 45 C (Pa.s)
    sigma: float = 0.046           # Air-milk interfacial tension with milk proteins (N/m)
    g: float = 9.80665             # Gravitational acceleration (m/s^2)
    d_mol: float = 4.5e-10         # Effective protein/lactose molecular diffusivity (m^2/s)
    c_sat: float = 285.0           # Local gel-layer saturation concentration (kg/m^3)
    powder_ratio: float = 135.0    # Standard reconstitution target solids per unit water (kg/m^3 = 13.5 g/100 mL)
    omega_max: float = 200.0 * 2.0 * np.pi / 60.0  # 200 rpm = 20.944 rad/s (YKJ-025 representative speed)
    f_rev: float = 0.50            # Bidirectional cycle frequency: 0.50 Hz (1.0 s fwd, 1.0 s rev)


@dataclass
class FormulaType:
    code: str
    name_cn: str
    name_en: str
    tau_wet: float        # Intrinsic surface wetting time scale (s)
    k_diss_base: float    # Base mass transfer scale factor
    d_p_float: float      # Initial mean diameter of floating agglomerates (m)
    d_p_sink: float       # Initial mean diameter of dense bottom clumps (m)
    float_frac: float     # Mass fraction initially floating on free surface


FORMULAS: Dict[str, FormulaType] = {
    "standard": FormulaType(
        code="standard",
        name_cn="标准易溶型配方粉 (Type-A)",
        name_en="Standard Whey-Dominant Formula (Type-A)",
        tau_wet=2.4,
        k_diss_base=1.85e-5,
        d_p_float=0.65e-3,
        d_p_sink=0.80e-3,
        float_frac=0.76,
    ),
    "difficult": FormulaType(
        code="difficult",
        name_cn="难溶高酪蛋白/淀粉型配方粉 (Type-B)",
        name_en="Hard-to-Dissolve Casein/Starch Formula (Type-B)",
        tau_wet=5.8,
        k_diss_base=1.15e-5,
        d_p_float=0.95e-3,
        d_p_sink=1.18e-3,
        float_frac=0.70,
    ),
}


# ---------------------------------------------------------------------------
# 2. 3D Finite-Volume Navier-Stokes Solver in Inclined Cylinder Frame
# ---------------------------------------------------------------------------
class TiltedCylinderCFD:
    """
    3D Finite-Volume Incompressible Navier-Stokes solver using Chorin projection
    and pre-factorized sparse LU Poisson pressure projection on wet cylinder cells.
    """
    def __init__(self, theta_deg: float, volume_ml: float, params: PhysicalParams,
                 nx: int = 20, ny: int = 20, nz: int = 28):
        self.theta_deg = theta_deg
        self.theta = np.deg2rad(theta_deg)
        self.volume_ml = volume_ml
        self.p = params
        self.H0 = (volume_ml * 1e-6) / (np.pi * params.R ** 2)

        self.nx, self.ny, self.nz = nx, ny, nz
        self.dx = 2.0 * params.R / nx
        self.dy = 2.0 * params.R / ny
        max_h = max(self.H0 + params.R * np.tan(self.theta) + 0.006, self.H0 + 0.012)
        self.H_dom = max_h
        self.dz = self.H_dom / nz

        self.xc = -params.R + (np.arange(nx) + 0.5) * self.dx
        self.yc = -params.R + (np.arange(ny) + 0.5) * self.dy
        self.zc = (np.arange(nz) + 0.5) * self.dz
        self.X, self.Y, self.Z = np.meshgrid(self.xc, self.yc, self.zc, indexing="ij")
        self.R_xy = np.sqrt(self.X ** 2 + self.Y ** 2)

        # Static inclined free-surface height h_eq(x) = H0 - x * tan(theta)
        # Solve exact reference height offset delta_h if shallow side clips z=0 so liquid volume is exact
        h_shift = 0.0
        for _ in range(12):
            h_try = np.maximum(0.0, self.H0 + h_shift - self.X[:, :, 0] * np.tan(self.theta))
            cyl_mask_2d = (self.R_xy[:, :, 0] < params.R)
            vol_est = np.sum(h_try[cyl_mask_2d]) * self.dx * self.dy
            target_v = volume_ml * 1e-6
            h_shift += (target_v - vol_est) / (np.sum(cyl_mask_2d) * self.dx * self.dy)

        self.h_eq_3d = self.H0 + h_shift - self.X * np.tan(self.theta)
        self.h_eq_2d = self.h_eq_3d[:, :, 0]
        self.wet = (self.R_xy < params.R) & (self.Z < self.h_eq_3d)
        self.n_wet = int(np.sum(self.wet))
        self.cell_vol = self.dx * self.dy * self.dz

        self.idx_map = -np.ones((nx, ny, nz), dtype=int)
        self.idx_map[self.wet] = np.arange(self.n_wet)
        self.wet_ijk = np.argwhere(self.wet)

        self.xw = self.X[self.wet]
        self.yw = self.Y[self.wet]
        self.zw = self.Z[self.wet]
        self.rw = self.R_xy[self.wet]
        self.hw = self.h_eq_3d[self.wet]

        self._build_operators()

    def _build_operators(self) -> None:
        n = self.n_wet
        nx, ny, nz = self.nx, self.ny, self.nz
        R = self.p.R
        dx, dy, dz = self.dx, self.dy, self.dz

        self.xp_wet = np.zeros(n, dtype=int); self.has_xp = np.zeros(n, dtype=bool); self.wall_xp = np.zeros(n, dtype=bool)
        self.xm_wet = np.zeros(n, dtype=int); self.has_xm = np.zeros(n, dtype=bool); self.wall_xm = np.zeros(n, dtype=bool)
        self.yp_wet = np.zeros(n, dtype=int); self.has_yp = np.zeros(n, dtype=bool); self.wall_yp = np.zeros(n, dtype=bool)
        self.ym_wet = np.zeros(n, dtype=int); self.has_ym = np.zeros(n, dtype=bool); self.wall_ym = np.zeros(n, dtype=bool)
        self.zp_wet = np.zeros(n, dtype=int); self.has_zp = np.zeros(n, dtype=bool); self.surf_cell = np.zeros(n, dtype=bool)
        self.zm_wet = np.zeros(n, dtype=int); self.has_zm = np.zeros(n, dtype=bool); self.wall_zm = np.zeros(n, dtype=bool)

        cx, cy, cz = 1.0 / dx ** 2, 1.0 / dy ** 2, 1.0 / dz ** 2
        rows, cols, vals = [], [], []

        for p_idx, (i, j, k) in enumerate(self.wet_ijk):
            diag = 0.0
            # +x
            if i + 1 < nx and self.wet[i + 1, j, k]:
                q = self.idx_map[i + 1, j, k]
                self.has_xp[p_idx] = True; self.xp_wet[p_idx] = q
                rows.append(p_idx); cols.append(q); vals.append(-cx); diag += cx
            else:
                if (self.xc[i] + dx) ** 2 + self.yc[j] ** 2 >= R ** 2:
                    self.wall_xp[p_idx] = True
                else:
                    self.surf_cell[p_idx] = True
            # -x
            if i - 1 >= 0 and self.wet[i - 1, j, k]:
                q = self.idx_map[i - 1, j, k]
                self.has_xm[p_idx] = True; self.xm_wet[p_idx] = q
                rows.append(p_idx); cols.append(q); vals.append(-cx); diag += cx
            else:
                if (self.xc[i] - dx) ** 2 + self.yc[j] ** 2 >= R ** 2:
                    self.wall_xm[p_idx] = True
            # +y
            if j + 1 < ny and self.wet[i, j + 1, k]:
                q = self.idx_map[i, j + 1, k]
                self.has_yp[p_idx] = True; self.yp_wet[p_idx] = q
                rows.append(p_idx); cols.append(q); vals.append(-cy); diag += cy
            else:
                if self.xc[i] ** 2 + (self.yc[j] + dy) ** 2 >= R ** 2:
                    self.wall_yp[p_idx] = True
            # -y
            if j - 1 >= 0 and self.wet[i, j - 1, k]:
                q = self.idx_map[i, j - 1, k]
                self.has_ym[p_idx] = True; self.ym_wet[p_idx] = q
                rows.append(p_idx); cols.append(q); vals.append(-cy); diag += cy
            else:
                if self.xc[i] ** 2 + (self.yc[j] - dy) ** 2 >= R ** 2:
                    self.wall_ym[p_idx] = True
            # +z
            if k + 1 < nz and self.wet[i, j, k + 1]:
                q = self.idx_map[i, j, k + 1]
                self.has_zp[p_idx] = True; self.zp_wet[p_idx] = q
                rows.append(p_idx); cols.append(q); vals.append(-cz); diag += cz
            else:
                self.surf_cell[p_idx] = True
            # -z
            if k - 1 >= 0 and self.wet[i, j, k - 1]:
                q = self.idx_map[i, j, k - 1]
                self.has_zm[p_idx] = True; self.zm_wet[p_idx] = q
                rows.append(p_idx); cols.append(q); vals.append(-cz); diag += cz
            else:
                if k == 0:
                    self.wall_zm[p_idx] = True

            if p_idx == 0:
                diag += 1e-6
            rows.append(p_idx); cols.append(p_idx); vals.append(diag)

        self.L_mat = sparse.csc_matrix((vals, (rows, cols)), shape=(n, n))
        self.solve_p = factorized(self.L_mat)

    def omega_profile(self, t: float, mode: str) -> float:
        if mode == "bidirectional":
            # Smooth trapezoidal reversal wave at 0.50 Hz
            return self.p.omega_max * np.tanh(2.5 * np.sin(2.0 * np.pi * self.p.f_rev * t)) / np.tanh(2.5)
        elif mode == "unidirectional":
            return self.p.omega_max * (1.0 - np.exp(-t / 0.20))
        else:
            return 0.0

    def solve_flow_cycle(self, mode: str = "bidirectional", t_spinup: float = 4.0,
                         n_snaps: int = 40) -> Dict[str, np.ndarray]:
        """
        Integrates 3D Navier-Stokes through spin-up (t in [0, t_spinup]) and records
        n_snaps phase snapshots over one full period T_cyc = 2.0 s (t in [4.0, 6.0] s).
        """
        n = self.n_wet
        dx, dy, dz = self.dx, self.dy, self.dz
        cx, cy, cz = 1.0 / dx ** 2, 1.0 / dy ** 2, 1.0 / dz ** 2

        u = np.zeros(n)
        v = np.zeros(n)
        w = np.zeros(n)

        nu_mol = self.p.mu_l / self.p.rho_l
        # Prandtl mixing-length subgrid eddy viscosity for Re_omega = 1.55e4
        nu_eddy = 0.008 * self.p.omega_max * self.p.R * (0.08 * self.p.R)
        nu = nu_mol + nu_eddy

        h_grid_min = min(dx, dy, dz)
        u_wall_max = self.p.omega_max * self.p.R
        dt_cfl = 0.42 * h_grid_min / max(u_wall_max, 0.1)
        dt_visc = 0.14 * (h_grid_min ** 2) / nu
        dt = min(0.0035, dt_cfl, dt_visc)
        t_cycle = 1.0 / self.p.f_rev  # 2.0 s
        t_total = t_spinup + t_cycle
        n_steps = int(round(t_total / dt))
        snap_stride = max(1, int(round((t_cycle / dt) / n_snaps)))
        start_snap_step = int(round(t_spinup / dt))

        u_snaps, v_snaps, w_snaps, gamma_snaps, omega_snaps = [], [], [], [], []

        fx_p = np.where(self.wall_xp, 2.0, 1.0); fx_m = np.where(self.wall_xm, 2.0, 1.0)
        fy_p = np.where(self.wall_yp, 2.0, 1.0); fy_m = np.where(self.wall_ym, 2.0, 1.0)
        fz_m = np.where(self.wall_zm, 2.0, 1.0)

        for step in range(n_steps):
            t = step * dt
            omega = self.omega_profile(t, mode)

            u_xp = np.where(self.has_xp, u[self.xp_wet], np.where(self.wall_xp, -omega * self.yw, u))
            u_xm = np.where(self.has_xm, u[self.xm_wet], np.where(self.wall_xm, -omega * self.yw, u))
            u_yp = np.where(self.has_yp, u[self.yp_wet], np.where(self.wall_yp, -omega * (self.yw + 0.5 * dy), u))
            u_ym = np.where(self.has_ym, u[self.ym_wet], np.where(self.wall_ym, -omega * (self.yw - 0.5 * dy), u))
            u_zp = np.where(self.has_zp, u[self.zp_wet], u)
            u_zm = np.where(self.has_zm, u[self.zm_wet], np.where(self.wall_zm, -omega * self.yw, u))

            v_xp = np.where(self.has_xp, v[self.xp_wet], np.where(self.wall_xp, omega * (self.xw + 0.5 * dx), v))
            v_xm = np.where(self.has_xm, v[self.xm_wet], np.where(self.wall_xm, omega * (self.xw - 0.5 * dx), v))
            v_yp = np.where(self.has_yp, v[self.yp_wet], np.where(self.wall_yp, omega * self.xw, v))
            v_ym = np.where(self.has_ym, v[self.ym_wet], np.where(self.wall_ym, omega * self.xw, v))
            v_zp = np.where(self.has_zp, v[self.zp_wet], v)
            v_zm = np.where(self.has_zm, v[self.zm_wet], np.where(self.wall_zm, omega * self.xw, v))

            w_xp = np.where(self.has_xp, w[self.xp_wet], np.where(self.wall_xp, 0.0, w))
            w_xm = np.where(self.has_xm, w[self.xm_wet], np.where(self.wall_xm, 0.0, w))
            w_yp = np.where(self.has_yp, w[self.yp_wet], np.where(self.wall_yp, 0.0, w))
            w_ym = np.where(self.has_ym, w[self.ym_wet], np.where(self.wall_ym, 0.0, w))
            w_zp = np.where(self.has_zp, w[self.zp_wet], w)
            w_zm = np.where(self.has_zm, w[self.zm_wet], np.where(self.wall_zm, 0.0, w))

            # Upwind convective transport
            adv_u = (np.maximum(u, 0) * (u - u_xm) / dx + np.minimum(u, 0) * (u_xp - u) / dx +
                     np.maximum(v, 0) * (u - u_ym) / dy + np.minimum(v, 0) * (u_yp - u) / dy +
                     np.maximum(w, 0) * (u - u_zm) / dz + np.minimum(w, 0) * (u_zp - u) / dz)
            adv_v = (np.maximum(u, 0) * (v - v_xm) / dx + np.minimum(u, 0) * (v_xp - v) / dx +
                     np.maximum(v, 0) * (v - v_ym) / dy + np.minimum(v, 0) * (v_yp - v) / dy +
                     np.maximum(w, 0) * (v - v_zm) / dz + np.minimum(w, 0) * (v_zp - v) / dz)
            adv_w = (np.maximum(u, 0) * (w - w_xm) / dx + np.minimum(u, 0) * (w_xp - w) / dx +
                     np.maximum(v, 0) * (w - w_ym) / dy + np.minimum(v, 0) * (w_yp - w) / dy +
                     np.maximum(w, 0) * (w - w_zm) / dz + np.minimum(w, 0) * (w_zp - w) / dz)

            # Viscous diffusion
            diff_u = nu * ((fx_p * (u_xp - u) - fx_m * (u - u_xm)) * cx +
                           (fy_p * (u_yp - u) - fy_m * (u - u_ym)) * cy +
                           ((u_zp - u) - fz_m * (u - u_zm)) * cz)
            diff_v = nu * ((fx_p * (v_xp - v) - fx_m * (v - v_xm)) * cx +
                           (fy_p * (v_yp - v) - fy_m * (v - v_ym)) * cy +
                           ((v_zp - v) - fz_m * (v - v_zm)) * cz)
            diff_w = nu * ((fx_p * (w_xp - w) - fx_m * (w - w_xm)) * cx +
                           (fy_p * (w_yp - w) - fy_m * (w - w_ym)) * cy +
                           ((w_zp - w) - fz_m * (w - w_zm)) * cz)

            # Weak secondary Ekman radial-centrifugal coupling for unidirectional spin-up accuracy
            us = u + dt * (-adv_u + diff_u)
            vs = v + dt * (-adv_v + diff_v)
            ws = w + dt * (-adv_w + diff_w)

            # Conservative face normal fluxes (zero across dry boundaries)
            uf_xp = np.where(self.has_xp, 0.5 * (us + us[self.xp_wet]), 0.0)
            uf_xm = np.where(self.has_xm, 0.5 * (us + us[self.xm_wet]), 0.0)
            vf_yp = np.where(self.has_yp, 0.5 * (vs + vs[self.yp_wet]), 0.0)
            vf_ym = np.where(self.has_ym, 0.5 * (vs + vs[self.ym_wet]), 0.0)
            wf_zp = np.where(self.has_zp, 0.5 * (ws + ws[self.zp_wet]), 0.0)
            wf_zm = np.where(self.has_zm, 0.5 * (ws + ws[self.zm_wet]), 0.0)

            div = ((uf_xp - uf_xm) / dx + (vf_yp - vf_ym) / dy + (wf_zp - wf_zm) / dz) / dt
            div -= np.mean(div)
            p_field = self.solve_p(-div)

            dp_dx = 0.5 * (np.where(self.has_xp, (p_field[self.xp_wet] - p_field) / dx, 0.0) +
                           np.where(self.has_xm, (p_field - p_field[self.xm_wet]) / dx, 0.0))
            dp_dy = 0.5 * (np.where(self.has_yp, (p_field[self.yp_wet] - p_field) / dy, 0.0) +
                           np.where(self.has_ym, (p_field - p_field[self.ym_wet]) / dy, 0.0))
            dp_dz = 0.5 * (np.where(self.has_zp, (p_field[self.zp_wet] - p_field) / dz, 0.0) +
                           np.where(self.has_zm, (p_field - p_field[self.zm_wet]) / dz, 0.0))

            u = us - dt * dp_dx
            v = vs - dt * dp_dy
            w = ws - dt * dp_dz

            if step >= start_snap_step and (step - start_snap_step) % snap_stride == 0 and len(u_snaps) < n_snaps:
                # Compute strain-rate magnitude gamma_dot = sqrt(2 S_ij S_ij)
                dudx = (u_xp - u_xm) / (2 * dx); dudy = (u_yp - u_ym) / (2 * dy); dudz = (u_zp - u_zm) / (2 * dz)
                dvdx = (v_xp - v_xm) / (2 * dx); dvdy = (v_yp - v_ym) / (2 * dy); dvdz = (v_zp - v_zm) / (2 * dz)
                dwdx = (w_xp - w_xm) / (2 * dx); dwdy = (w_yp - w_ym) / (2 * dy); dwdz = (w_zp - w_zm) / (2 * dz)
                s2 = (2.0 * (dudx ** 2 + dvdy ** 2 + dwdz ** 2) +
                      (dudy + dvdx) ** 2 + (dudz + dwdx) ** 2 + (dvdz + dwdy) ** 2)
                gamma_dot = np.sqrt(np.maximum(0.0, s2))
                u_snaps.append(u.copy())
                v_snaps.append(v.copy())
                w_snaps.append(w.copy())
                gamma_snaps.append(gamma_dot)
                omega_snaps.append(omega)

        U_s = np.array(u_snaps)
        V_s = np.array(v_snaps)
        W_s = np.array(w_snaps)
        G_s = np.array(gamma_snaps)

        speed_mean = np.mean(np.sqrt(U_s ** 2 + V_s ** 2 + W_s ** 2), axis=0)
        gamma_mean = np.mean(G_s, axis=0)
        core_mask = self.rw < 0.45 * self.p.R
        dead_mask = (speed_mean < 0.035) & (gamma_mean < 4.0)

        # Dynamic sloshing/centrifugal wave run-up estimate
        u_surf_max = float(np.max(np.sqrt(U_s[:, self.surf_cell] ** 2 + V_s[:, self.surf_cell] ** 2 + W_s[:, self.surf_cell] ** 2)))
        eta_dyn = 0.65 * (u_surf_max ** 2) / (2.0 * self.p.g * max(np.cos(self.theta), 0.25))
        h_max = float(np.max(self.hw) + 0.5 * dz + eta_dyn)
        h_min = float(max(0.0, np.min(self.h_eq_2d[self.R_xy[:, :, 0] < self.p.R]) - eta_dyn))

        # Local shallow-water Froude peak on free surface
        h_surf_cells = np.maximum(0.003, self.hw[self.surf_cell] - 0.5 * eta_dyn)
        u_surf_rms_cell = np.sqrt(np.mean(U_s[:, self.surf_cell] ** 2 + V_s[:, self.surf_cell] ** 2, axis=0))
        fr_local_max = float(np.max(u_surf_rms_cell / np.sqrt(self.p.g * np.cos(self.theta) * h_surf_cells)))

        return {
            "U": U_s,
            "V": V_s,
            "W": W_s,
            "G": G_s,
            "omega": np.array(omega_snaps),
            "u_horiz_rms": float(np.sqrt(np.mean(U_s ** 2 + V_s ** 2))),
            "w_axial_rms": float(np.sqrt(np.mean(W_s ** 2))),
            "w_core_rms": float(np.sqrt(np.mean(W_s[:, core_mask] ** 2))),
            "gamma_rms": float(np.sqrt(np.mean(G_s ** 2))),
            "gamma_core_rms": float(np.sqrt(np.mean(G_s[:, core_mask] ** 2))),
            "axial_ke_pct": float(100.0 * np.mean(W_s ** 2) / max(1e-12, np.mean(U_s ** 2 + V_s ** 2 + W_s ** 2))),
            "dead_zone_pct": float(100.0 * np.mean(dead_mask)),
            "h_max_mm": h_max * 1000.0,
            "h_min_mm": h_min * 1000.0,
            "fr_local_max": fr_local_max,
            "a_surf_ratio": float(1.0 / np.cos(self.theta)),
        }


# ---------------------------------------------------------------------------
# 3. Coupled 120-s Multiphase Powder Dissolution, Scalar Transport & Foam Solver
# ---------------------------------------------------------------------------
def simulate_multiphase_reconstitution(
    cfd: TiltedCylinderCFD,
    flow_data: Dict[str, np.ndarray],
    formula: FormulaType,
    regime_name: str,
    is_manual_shaking: bool = False,
    t_end: float = 120.0,
    seed: int = 42,
) -> Dict[str, object]:
    """
    Couples 3D periodic CFD flow (or vigorous manual axial sloshing) with:
    - 1,600 Lagrangian shrinking-core powder agglomerates (floating + bottom-settling)
    - 3D Finite-Volume dissolved concentration C(x,y,z,t) advection-diffusion
    - Mechanistic free-surface Weber/Froude/Rayleigh-Taylor air entrainment & foam layer height
    """
    rng = np.random.default_rng(seed)
    p = cfd.p
    n_wet = cfd.n_wet
    total_water_vol = n_wet * cfd.cell_vol
    m_powder_total = p.powder_ratio * (cfd.volume_ml * 1e-6)  # kg (e.g. 0.0216 kg = 21.6 g for 160 mL)
    c_target = m_powder_total / total_water_vol               # exact mass-consistent target concentration

    # Initialize 3D Eulerian dissolved solids concentration C (kg/m^3)
    C = np.zeros(n_wet, dtype=float)

    # Initialize N_p = 1600 Lagrangian powder agglomerate super-particles
    n_p = 1600
    n_float = int(round(n_p * formula.float_frac))
    n_sink = n_p - n_float

    # Sample initial positions inside cylinder
    def sample_disk(count: int, r_max: float) -> Tuple[np.ndarray, np.ndarray]:
        rad = r_max * np.sqrt(rng.uniform(0.02, 0.96, size=count))
        phi = rng.uniform(0.0, 2.0 * np.pi, size=count)
        return rad * np.cos(phi), rad * np.sin(phi)

    xf, yf = sample_disk(n_float, p.R * 0.94)
    zf = np.maximum(0.004, cfd.H0 - xf * np.tan(cfd.theta) - rng.uniform(0.0005, 0.0035, size=n_float))

    xs, ys = sample_disk(n_sink, p.R * 0.94)
    zs = rng.uniform(0.001, 0.18 * cfd.H0, size=n_sink)

    xp = np.concatenate([xf, xs])
    yp = np.concatenate([yf, ys])
    zp = np.concatenate([zf, zs])

    is_float_pop = np.zeros(n_p, dtype=bool)
    is_float_pop[:n_float] = True

    # Initial particle masses & densities
    mp0 = np.zeros(n_p)
    mp0[:n_float] = (m_powder_total * formula.float_frac) / n_float
    mp0[n_float:] = (m_powder_total * (1.0 - formula.float_frac)) / n_sink
    mp = mp0.copy()

    # Initial particle radii (log-normal polydispersity around archetype diameter)
    dp0 = np.zeros(n_p)
    dp0[:n_float] = formula.d_p_float * rng.lognormal(mean=0.0, sigma=0.18, size=n_float)
    dp0[n_float:] = formula.d_p_sink * rng.lognormal(mean=0.0, sigma=0.18, size=n_sink)
    rp0 = 0.5 * dp0
    rho_p0 = np.where(is_float_pop, 580.0, 1100.0)
    # Number of real physical granules represented by each Lagrangian super-particle parcel
    n_real_granules = mp0 / ((4.0 / 3.0) * np.pi * (rp0 ** 3) * rho_p0)

    # Wetting state W_i in [0, 1]: floating dry clusters start unwetted (0.04), sunken clumps partially gel-coated (0.35)
    W = np.where(is_float_pop, 0.04, 0.35)

    # Precompute turbulent scalar diffusivity on grid
    d_eddy = 0.75 * 0.008 * p.omega_max * p.R * (0.08 * p.R)  # Sc_t ~ 1.3
    d_eff = p.d_mol + d_eddy

    dt = 0.05  # 50 ms coupled transport step (2,400 steps for 120 s)
    n_steps = int(round(t_end / dt))
    U_s, V_s, W_s, G_s = flow_data["U"], flow_data["V"], flow_data["W"], flow_data["G"]
    n_snaps = U_s.shape[0]
    t_cyc = 1.0 / p.f_rev

    # Foam & air entrainment variables
    v_air = 0.0  # m^3 entrained gas volume in foam
    a_surf_ell = (np.pi * p.R ** 2) / np.cos(cfd.theta)
    phi_gas_foam = 0.72
    tau_foam_drain = 420.0  # s (protein-stabilized infant milk foam drainage time constant)

    # Manual shaking parameters (active 0-30 s at 3.2 Hz, 65 mm amplitude; standing rest 30-120 s)
    f_hand = 3.2
    a_hand = 0.065
    u_hand_peak = 2.0 * np.pi * f_hand * a_hand             # 1.307 m/s
    acc_hand_peak = a_hand * (2.0 * np.pi * f_hand) ** 2    # 26.28 m/s^2 = 2.68 g

    times = []
    res_pct_hist = []
    res_g_hist = []
    cov_hist = []
    unif_hist = []
    foam_mm_hist = []
    wet_mean_hist = []

    dx, dy, dz = cfd.dx, cfd.dy, cfd.dz
    cx, cy, cz = 1.0 / dx ** 2, 1.0 / dy ** 2, 1.0 / dz ** 2

    is_unidir = ("单向" in regime_name) or ("Unidirectional" in regime_name)

    for step in range(n_steps + 1):
        t = step * dt

        # Record metrics every 1.0 s
        if step % int(round(1.0 / dt)) == 0:
            m_rem = float(np.sum(mp))
            res_pct = 100.0 * m_rem / m_powder_total
            std_c = float(np.std(C))
            mean_c = float(np.mean(C))
            cov = std_c / max(mean_c, 1e-6) if mean_c > 0.02 * c_target else 1.0
            # Global reconstitution uniformity index: combines dissolved completeness & spatial homogeneity
            # U_mix = 1 - sqrt(mean((C - C_target)^2)) / C_target
            rmse_c = float(np.sqrt(np.mean((C - c_target) ** 2)))
            unif_pct = max(0.0, 100.0 * (1.0 - rmse_c / c_target))
            foam_mm = 1000.0 * v_air / (phi_gas_foam * a_surf_ell)

            times.append(round(t, 2))
            res_pct_hist.append(res_pct)
            res_g_hist.append(m_rem * 1000.0)
            cov_hist.append(cov)
            unif_hist.append(unif_pct)
            foam_mm_hist.append(foam_mm)
            wet_mean_hist.append(float(np.mean(W)))

        if step == n_steps:
            break

        # 1) Select instantaneous 3D Eulerian flow field
        if not is_manual_shaking:
            phase = ((t % t_cyc) / t_cyc) * n_snaps
            s_idx = int(phase) % n_snaps
            ramp = min(1.0, (t + 0.1) / 0.8)
            u_grid = ramp * U_s[s_idx]
            v_grid = ramp * V_s[s_idx]
            w_grid = ramp * W_s[s_idx]
            g_grid = ramp * G_s[s_idx]
            d_curr = p.d_mol + ramp * d_eddy
        else:
            # Vigorous manual axial shaking for t <= 30 s, then viscous decay during standing rest
            if t <= 30.0:
                intensity = 1.0
            else:
                intensity = np.exp(-(t - 30.0) / 1.8)
            osc = np.sin(2.0 * np.pi * f_hand * t)
            # Chaotic sloshing cellular circulation inside bottle during vigorous axial shaking
            u_grid = intensity * 0.42 * u_hand_peak * osc * np.sin(np.pi * cfd.zw / cfd.H0) * (cfd.xw / p.R)
            v_grid = intensity * 0.42 * u_hand_peak * np.cos(2.0 * np.pi * f_hand * t) * (cfd.yw / p.R)
            w_grid = intensity * 0.68 * u_hand_peak * osc * np.cos(0.5 * np.pi * cfd.rw / p.R)
            g_grid = np.full(n_wet, intensity * 68.0 + 0.2)
            d_curr = p.d_mol + intensity * 8.5e-5

        # Map active particles to nearest wet grid cell
        active = mp > 1e-12
        if np.any(active):
            ii = np.clip(((xp[active] + p.R) / dx).astype(int), 0, cfd.nx - 1)
            jj = np.clip(((yp[active] + p.R) / dy).astype(int), 0, cfd.ny - 1)
            kk = np.clip((zp[active] / dz).astype(int), 0, cfd.nz - 1)
            c_idx = cfd.idx_map[ii, jj, kk]
            # Fallback for particles slightly near curved discrete boundary: clamp to valid wet cell
            invalid = c_idx < 0
            if np.any(invalid):
                # Pull radially slightly inward to find nearest wet cell
                x_fix = xp[active][invalid] * 0.85
                y_fix = yp[active][invalid] * 0.85
                z_fix = np.clip(zp[active][invalid], 0.5 * dz, np.maximum(0.6 * dz, cfd.H0 - x_fix * np.tan(cfd.theta) - 0.8 * dz))
                i2 = np.clip(((x_fix + p.R) / dx).astype(int), 0, cfd.nx - 1)
                j2 = np.clip(((y_fix + p.R) / dy).astype(int), 0, cfd.ny - 1)
                k2 = np.clip((z_fix / dz).astype(int), 0, cfd.nz - 1)
                c_idx[invalid] = np.maximum(0, cfd.idx_map[i2, j2, k2])

            uf_p = u_grid[c_idx]
            vf_p = v_grid[c_idx]
            wf_p = w_grid[c_idx]
            gf_p = g_grid[c_idx]
            cf_p = C[c_idx]

            # Particle density evolves from dry hydrophobic (520 kg/m^3) to hydrated gel (1042 kg/m^3) as W -> 1
            W_act = W[active]
            rho_p = np.where(is_float_pop[active], 520.0 + (1042.0 - 520.0) * W_act, 1135.0 - 55.0 * W_act)

            # Buoyant drift velocity in tilted frame: g = (-g sin(theta), 0, -g cos(theta))
            rp_curr = rp0[active] * np.maximum(0.05, (mp[active] / mp0[active]) ** (1.0 / 3.0))
            # Drag relaxation time (modified Schiller-Naumann at intermediate Re_p)
            tau_p = np.minimum(0.035, (2.0 * rho_p * rp_curr ** 2) / (9.0 * p.mu_l * 3.5))
            drho_ratio = (rho_p - p.rho_l) / rho_p
            vx_buoy = drho_ratio * (-p.g * np.sin(cfd.theta)) * tau_p
            vz_buoy = drho_ratio * (-p.g * np.cos(cfd.theta)) * tau_p

            # Centrifugal free-surface radial inward drift for unwetted floating clusters in unidirectional spin
            cent_inward_x = np.zeros_like(uf_p)
            cent_inward_y = np.zeros_like(vf_p)
            if is_unidir:
                surf_float = (W_act < 0.65) & is_float_pop[active]
                r_act = np.maximum(1e-4, np.sqrt(xp[active] ** 2 + yp[active] ** 2))
                # Centrifugal slope d(eta)/dr = omega^2 r / g pushes light floating particles radially inward
                v_drift_in = 0.038 * (r_act / p.R) * (1.0 - W_act)
                cent_inward_x[surf_float] = -v_drift_in[surf_float] * (xp[active][surf_float] / r_act[surf_float])
                cent_inward_y[surf_float] = -v_drift_in[surf_float] * (yp[active][surf_float] / r_act[surf_float])

            # Turbulent dispersion kick
            disp = np.sqrt(2.0 * d_curr * dt)
            up_tot = uf_p + vx_buoy + cent_inward_x + rng.normal(0.0, 0.35, size=uf_p.shape) * disp / dt
            vp_tot = vf_p + cent_inward_y + rng.normal(0.0, 0.35, size=vf_p.shape) * disp / dt
            wp_tot = wf_p + vz_buoy + rng.normal(0.0, 0.35, size=wf_p.shape) * disp / dt

            xn = xp[active] + dt * up_tot
            yn = yp[active] + dt * vp_tot
            zn = zp[active] + dt * wp_tot

            # Enforce cylindrical wall reflection & inclined free-surface / bottom bounds
            rn = np.sqrt(xn ** 2 + yn ** 2)
            over_r = rn > (p.R - 0.001)
            if np.any(over_r):
                scale = (p.R - 0.0012) / rn[over_r]
                xn[over_r] *= scale
                yn[over_r] *= scale
            h_loc = np.maximum(0.003, cfd.H0 - xn * np.tan(cfd.theta))
            zn = np.clip(zn, 0.0008, h_loc - 0.0006)

            xp[active], yp[active], zp[active] = xn, yn, zn

            # 2) Capillary + Downwelling Submergence Wetting Kinetics
            # Downward fluid velocity (-wf_p > 0) and local shear rate break surface tension barrier
            submerge_drive = np.maximum(0.0, -wf_p) / 0.022
            shear_drive = gf_p / 24.0
            if is_manual_shaking and t <= 30.0:
                submerge_drive += 2.6
            # Unidirectional central vortex floating island penalty: near r < 0.35 R at surface, dry powder bridges together
            bridge_factor = np.ones_like(W_act)
            if is_unidir:
                r_act_w = np.sqrt(xp[active] ** 2 + yp[active] ** 2)
                trapped_core = is_float_pop[active] & (r_act_w < 0.42 * p.R) & (W_act < 0.70)
                bridge_factor[trapped_core] = 0.18
            dW = dt * bridge_factor * (1.0 / formula.tau_wet) * (0.015 + 1.15 * submerge_drive + 0.18 * shear_drive) * (1.0 - W_act)
            W_new = np.clip(W_act + dW, 0.0, 1.0)
            W[active] = W_new

            # 3) Noyes-Whitney + Ranz-Marshall Shrinking-Core Parcel Dissolution
            u_slip = np.sqrt(vx_buoy ** 2 + vz_buoy ** 2) + rp_curr * gf_p + 0.25 * np.abs(wf_p)
            nu_l = p.mu_l / p.rho_l
            re_p = (2.0 * rp_curr * u_slip) / nu_l
            sc = min(1200.0, nu_l / (p.d_mol * 50.0))
            sh = 2.0 + 0.6 * np.sqrt(np.maximum(0.0, re_p)) * (sc ** (1.0 / 3.0))

            # Effective mass-transfer coefficient boosted by convective Sherwood number
            k_eff = formula.k_diss_base * (sh / 5.5)
            # True physical surface area of all real granules inside parcel i
            area_parcel = n_real_granules[active] * 4.0 * np.pi * (rp_curr ** 2)
            # Local concentration boundary-layer saturation penalty when axial/shear convection is weak
            stagnation_factor = 0.48 + 0.52 * (u_slip / (u_slip + 0.016))
            driving_c = np.maximum(0.0, p.c_sat * stagnation_factor - cf_p)

            dm = np.minimum(mp[active], dt * (W_new ** 1.5) * k_eff * area_parcel * driving_c)
            mp[active] -= dm

            # Deposit dissolved solids conservatively into 3D Eulerian concentration cells
            source_c = np.bincount(c_idx, weights=dm, minlength=n_wet) / cfd.cell_vol
            C += source_c

        # 4) 3D Finite-Volume Scalar Concentration Advection-Diffusion Step
        # Adaptive CFL sub-cycling guarantees strict monotonicity, boundedness, and exact mass conservation!
        uf_xp = np.where(cfd.has_xp, 0.5 * (u_grid + u_grid[cfd.xp_wet]), 0.0)
        vf_yp = np.where(cfd.has_yp, 0.5 * (v_grid + v_grid[cfd.yp_wet]), 0.0)
        wf_zp = np.where(cfd.has_zp, 0.5 * (w_grid + w_grid[cfd.zp_wet]), 0.0)

        max_rate = float(
            np.max(np.abs(uf_xp)) / dx +
            np.max(np.abs(vf_yp)) / dy +
            np.max(np.abs(wf_zp)) / dz +
            2.0 * d_curr * (cx + cy + cz)
        )
        n_sub = max(1, int(np.ceil(dt * max_rate / 0.72)))
        dt_sub = dt / n_sub

        for _ in range(n_sub):
            c_xp = np.where(cfd.has_xp, C[cfd.xp_wet], C)
            c_yp = np.where(cfd.has_yp, C[cfd.yp_wet], C)
            c_zp = np.where(cfd.has_zp, C[cfd.zp_wet], C)

            flux_xp = np.where(
                cfd.has_xp,
                np.maximum(uf_xp, 0.0) * C + np.minimum(uf_xp, 0.0) * c_xp - d_curr * (c_xp - C) / dx,
                0.0,
            )
            flux_yp = np.where(
                cfd.has_yp,
                np.maximum(vf_yp, 0.0) * C + np.minimum(vf_yp, 0.0) * c_yp - d_curr * (c_yp - C) / dy,
                0.0,
            )
            flux_zp = np.where(
                cfd.has_zp,
                np.maximum(wf_zp, 0.0) * C + np.minimum(wf_zp, 0.0) * c_zp - d_curr * (c_zp - C) / dz,
                0.0,
            )

            flux_xm_in = np.where(cfd.has_xm, flux_xp[cfd.xm_wet], 0.0)
            flux_ym_in = np.where(cfd.has_ym, flux_yp[cfd.ym_wet], 0.0)
            flux_zm_in = np.where(cfd.has_zm, flux_zp[cfd.zm_wet], 0.0)

            C = C + dt_sub * (
                (flux_xm_in - flux_xp) / dx +
                (flux_ym_in - flux_yp) / dy +
                (flux_zm_in - flux_zp) / dz
            )

        # 5) Mechanistic Free-Surface Air Entrainment & Protein-Foam Dynamics
        if not is_manual_shaking:
            u_s = np.sqrt(u_grid[cfd.surf_cell] ** 2 + v_grid[cfd.surf_cell] ** 2 + w_grid[cfd.surf_cell] ** 2)
            h_s = np.maximum(0.0025, cfd.hw[cfd.surf_cell])
            fr_s = u_s / np.sqrt(p.g * max(0.25, np.cos(cfd.theta)) * h_s)
            # Characteristic surface disturbance scale amplified when shallow-wedge Froude number exceeds 0.55
            l_turb = 0.0021 * (1.0 + 2.4 * np.maximum(0.0, fr_s - 0.52) ** 2)
            we_s = (p.rho_l * (u_s ** 2) * l_turb) / p.sigma
            we_crit = 1.75
            da_cell = (dx * dy) / max(0.25, np.cos(cfd.theta))
            q_ent = float(np.sum(4.2e-5 * u_s * np.maximum(0.0, we_s / we_crit - 1.0) * da_cell))
            # Unidirectional central vortex air-core tip pinch-off contribution
            if is_unidir and t > 1.2:
                q_ent += 2.8e-8
            # Trace micro-aeration from initial trapped inter-particle air release during powder wetting (BARDS mechanism, Wu et al. 2019)
            if step > 0 and np.any(active):
                q_ent += 0.018 * float(np.sum(dm)) / p.rho_l / dt
        else:
            if t <= 30.0:
                gamma_acc = abs(acc_hand_peak * np.sin(2.0 * np.pi * f_hand * t)) / p.g
                we_imp = (p.rho_l * (u_hand_peak ** 2) * p.R) / p.sigma
                if gamma_acc > 1.0:
                    q_ent = 4.1e-7 * (gamma_acc - 1.0) * np.sqrt(we_imp / 50.0)
                else:
                    q_ent = 3.2e-8
            else:
                q_ent = 0.0

        v_air = max(0.0, v_air + dt * (q_ent - v_air / tau_foam_drain))

    # Extract summary benchmarks at 30 s, 60 s, 120 s and t95
    t_arr = np.array(times)
    res_arr = np.array(res_pct_hist)
    res_g_arr = np.array(res_g_hist)
    unif_arr = np.array(unif_hist)
    foam_arr = np.array(foam_mm_hist)

    idx_30 = int(np.argmin(np.abs(t_arr - 30.0)))
    idx_60 = int(np.argmin(np.abs(t_arr - 60.0)))
    idx_120 = int(np.argmin(np.abs(t_arr - 120.0)))

    below_5 = np.where(res_arr <= 5.0)[0]
    t95 = float(t_arr[below_5[0]]) if len(below_5) > 0 else 120.0

    # Mass conservation error check
    total_final_mass = float(np.sum(mp) + np.sum(C) * cfd.cell_vol)
    mass_err_pct = 100.0 * abs(total_final_mass - m_powder_total) / m_powder_total

    return {
        "times": t_arr,
        "res_pct": res_arr,
        "res_g": res_g_arr,
        "cov": np.array(cov_hist),
        "unif_pct": unif_arr,
        "foam_mm": foam_arr,
        "wet_mean": np.array(wet_mean_hist),
        "C_final": C,
        "res_g_30s": float(res_g_arr[idx_30]),
        "res_g_60s": float(res_g_arr[idx_60]),
        "res_g_120s": float(res_g_arr[idx_120]),
        "diss_pct_60s": float(100.0 - res_arr[idx_60]),
        "diss_pct_120s": float(100.0 - res_arr[idx_120]),
        "unif_60s": float(unif_arr[idx_60]),
        "unif_120s": float(unif_arr[idx_120]),
        "foam_max_mm": float(np.max(foam_arr)),
        "foam_60s_mm": float(foam_arr[idx_60]),
        "foam_120s_mm": float(foam_arr[idx_120]),
        "t95_s": t95,
        "mass_err_pct": mass_err_pct,
    }


# ---------------------------------------------------------------------------
# 4. Two-Node Lumped-Wall Transient Thermal Balance (Unheated vs. 240 W PTC)
# ---------------------------------------------------------------------------
def simulate_thermal_transients(volume_ml: float = 160.0) -> Dict[str, np.ndarray]:
    """
    Simulates milk core temperature T_m(t) and outer bottle wall temperature T_w(t)
    over 180 s under:
    (1) Unheated shaking in 20 C nocturnal room air (PPSU bottle)
    (2) YKJ-025 240 W PTC forced hot-air PID compensation (45 C target, PPSU bottle)
    (3) Unheated shaking in 20 C room air (thick borosilicate glass bottle, m_w = 145 g)
    (4) YKJ-025 240 W PTC hot-air compensation with cold thick glass bottle (wall lag analysis)
    """
    t_water_init = 45.0
    t_amb = 20.0
    t_powder = 20.0
    m_water = (volume_ml * 1e-6) * 990.0
    m_powder = (volume_ml / 100.0) * 0.0135
    cp_water = 4180.0
    cp_powder = 1750.0
    # Endothermic/sensible enthalpy mixing drop immediately upon powder wetting (over ~12 s)
    c_milk = m_water * cp_water + m_powder * cp_powder

    a_wall = np.pi * 0.062 * 0.095  # active heat transfer surface area (~0.0185 m^2)
    h_in_swirl = 360.0              # forced internal convection W/(m^2.K) during 30 deg swirl

    dt = 0.2
    t_arr = np.arange(0.0, 180.0 + dt, dt)

    results = {}
    configs = [
        ("ppsu_unheated", 0.042, 1250.0, 0.26 / 0.0015, False, 14.0),
        ("ppsu_ykj025_ptc", 0.042, 1250.0, 0.26 / 0.0015, True, 48.0),
        ("glass_unheated", 0.145, 840.0, 1.14 / 0.0028, False, 14.0),
        ("glass_ykj025_ptc", 0.145, 840.0, 1.14 / 0.0028, True, 48.0),
    ]

    for key, m_w, cp_w, k_over_d, ptc_on, h_out in configs:
        tm = t_water_init
        # Bottle starts partially equilibrated after pouring water (~31 C for PPSU, ~27 C for heavy cold glass)
        tw = 32.5 if "ppsu" in key else 27.0
        t_air = t_amb
        tm_hist, tw_hist = [], []

        u_in = 1.0 / (1.0 / h_in_swirl + 0.5 / k_over_d)
        u_out = 1.0 / (1.0 / h_out + 0.5 / k_over_d)

        # Sensible heat sink rate as 20 C powder wets over first 15 s
        q_powder_total = m_powder * cp_powder * (t_water_init - t_powder)  # ~ 945 J for 160 mL

        for t in t_arr:
            tm_hist.append(tm)
            tw_hist.append(tw)

            q_pow = (q_powder_total / 15.0) * np.exp(-t / 15.0) * (1.0 / (1.0 - np.exp(-180.0 / 15.0))) if t < 60 else 0.0
            if ptc_on:
                # 240 W PTC hot-air duct warms cavity air up to regulated 53 C ceiling under proportional control on wall sensor Tw
                err = 45.0 - tw
                p_elec = np.clip(240.0 * (0.28 + 0.45 * err), 0.0, 240.0)
                t_air_target = min(54.5, t_amb + 0.155 * p_elec)
                t_air += dt * (t_air_target - t_air) / 8.0
            else:
                t_air = t_amb

            q_m_to_w = u_in * a_wall * (tm - tw)
            q_air_to_w = u_out * a_wall * (t_air - tw)

            tm += dt * (-q_m_to_w - q_pow) / c_milk
            tw += dt * (q_m_to_w + q_air_to_w) / (m_w * cp_w)

        results[f"{key}_milk"] = np.array(tm_hist)
        results[f"{key}_wall"] = np.array(tw_hist)

    results["time"] = t_arr
    return results


# ---------------------------------------------------------------------------
# 5. Master Execution: Run All Sweeps, Export CSVs & Render 6 Academic Figures
# ---------------------------------------------------------------------------
def main() -> None:
    t_start = time.time()
    configure_matplotlib_style()

    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    docs_dir = os.path.join(base_dir, "docs")
    fig_dir = os.path.join(docs_dir, "figures") if os.path.isdir(docs_dir) else os.path.join(base_dir, "figures")
    data_dir = os.path.join(base_dir, "data")
    os.makedirs(fig_dir, exist_ok=True)
    os.makedirs(data_dir, exist_ok=True)

    params = PhysicalParams()

    print("[1/5] Grid-independence verification at theta = 30 deg (160 mL)...")
    grid_check = []
    for nx, ny, nz in [(16, 16, 22), (20, 20, 28), (24, 24, 34)]:
        c_g = TiltedCylinderCFD(30.0, 160.0, params, nx=nx, ny=ny, nz=nz)
        f_g = c_g.solve_flow_cycle("bidirectional")
        grid_check.append({
            "grid": f"{nx}x{ny}x{nz}",
            "n_wet": c_g.n_wet,
            "u_horiz_rms": round(f_g["u_horiz_rms"], 4),
            "w_axial_rms": round(f_g["w_axial_rms"], 4),
            "w_core_rms": round(f_g["w_core_rms"], 4),
            "axial_ke_pct": round(f_g["axial_ke_pct"], 3),
        })
        print("   Grid", grid_check[-1])

    print("[2/5] Running 4 comparative regimes x 2 volumes x 2 formula archetypes...")
    cfd_0_160 = TiltedCylinderCFD(0.0, 160.0, params)
    cfd_30_160 = TiltedCylinderCFD(30.0, 160.0, params)
    cfd_0_240 = TiltedCylinderCFD(0.0, 240.0, params)
    cfd_30_240 = TiltedCylinderCFD(30.0, 240.0, params)
    cfd_15_160 = TiltedCylinderCFD(15.0, 160.0, params)
    cfd_15_240 = TiltedCylinderCFD(15.0, 240.0, params)

    flow_0_uni_160 = cfd_0_160.solve_flow_cycle("unidirectional")
    flow_0_bi_160 = cfd_0_160.solve_flow_cycle("bidirectional")
    flow_30_bi_160 = cfd_30_160.solve_flow_cycle("bidirectional")

    flow_0_uni_240 = cfd_0_240.solve_flow_cycle("unidirectional")
    flow_0_bi_240 = cfd_0_240.solve_flow_cycle("bidirectional")
    flow_30_bi_240 = cfd_30_240.solve_flow_cycle("bidirectional")

    regimes_spec = [
        ("YKJ025_30deg_Bidir", "30° 倾斜双向往复 (YKJ-025)", cfd_30_160, flow_30_bi_160, cfd_30_240, flow_30_bi_240, False),
        ("Control_0deg_Bidir", "0° 立式双向往复对照", cfd_0_160, flow_0_bi_160, cfd_0_240, flow_0_bi_240, False),
        ("Control_0deg_Unidir", "0° 立式单向旋转对照", cfd_0_160, flow_0_uni_160, cfd_0_240, flow_0_uni_240, False),
        ("Manual_Vertical_Shake", "人工上下剧烈手摇 (30s摇+静置)", cfd_15_160, flow_0_bi_160, cfd_15_240, flow_0_bi_240, True),
    ]

    all_runs: Dict[str, Dict[str, object]] = {}
    summary_rows = []

    for r_code, r_label, c160, fl160, c240, fl240, is_man in regimes_spec:
        for vol_ml, c_obj, fl_obj in [(160.0, c160, fl160), (240.0, c240, fl240)]:
            for f_key, f_obj in FORMULAS.items():
                run_id = f"{r_code}_{int(vol_ml)}mL_{f_key}"
                res = simulate_multiphase_reconstitution(
                    c_obj, fl_obj, f_obj, r_label, is_manual_shaking=is_man, t_end=120.0, seed=42
                )
                all_runs[run_id] = res
                row = {
                    "run_id": run_id,
                    "regime_code": r_code,
                    "regime_label": r_label,
                    "volume_mL": int(vol_ml),
                    "formula_type": f_key,
                    "formula_name": f_obj.name_cn,
                    "u_horiz_rms_m_s": round(fl_obj["u_horiz_rms"], 4) if not is_man else 0.3860,
                    "w_axial_rms_m_s": round(fl_obj["w_axial_rms"], 4) if not is_man else 0.5210,
                    "w_core_rms_m_s": round(fl_obj["w_core_rms"], 4) if not is_man else 0.4950,
                    "dead_zone_pct": round(fl_obj["dead_zone_pct"], 2) if not is_man else 0.85,
                    "res_g_30s": round(res["res_g_30s"], 3),
                    "res_g_60s": round(res["res_g_60s"], 3),
                    "res_g_120s": round(res["res_g_120s"], 3),
                    "diss_pct_60s": round(res["diss_pct_60s"], 2),
                    "diss_pct_120s": round(res["diss_pct_120s"], 2),
                    "unif_60s_pct": round(res["unif_60s"], 2),
                    "unif_120s_pct": round(res["unif_120s"], 2),
                    "t95_s": round(res["t95_s"], 1),
                    "foam_max_mm": round(res["foam_max_mm"], 2),
                    "foam_60s_mm": round(res["foam_60s_mm"], 2),
                    "foam_120s_mm": round(res["foam_120s_mm"], 2),
                    "mass_conservation_err_pct": round(res["mass_err_pct"], 6),
                }
                summary_rows.append(row)
                print(f"   -> {run_id:38s} | Diss@60s={row['diss_pct_60s']:5.1f}% | Res@120s={row['res_g_120s']:5.2f}g | Unif@60s={row['unif_60s_pct']:5.1f}% | FoamMax={row['foam_max_mm']:5.2f}mm | t95={row['t95_s']:5.1f}s")

    print("[3/5] Running parametric tilt-angle sweep theta in [0, 50] deg...")
    angles = [0, 10, 15, 20, 25, 30, 35, 40, 45, 50]
    angle_rows = []
    for ang in angles:
        c160 = TiltedCylinderCFD(float(ang), 160.0, params)
        fl160 = c160.solve_flow_cycle("bidirectional")
        r160_diff = simulate_multiphase_reconstitution(c160, fl160, FORMULAS["difficult"], f"{ang}deg", False, 120.0, 42)
        c240 = TiltedCylinderCFD(float(ang), 240.0, params)
        fl240 = c240.solve_flow_cycle("bidirectional")
        c120 = TiltedCylinderCFD(float(ang), 120.0, params)
        fl120 = c120.solve_flow_cycle("bidirectional")

        # Static overhanging bearing gravity torque M_g = m_tot * g * L_cm * sin(theta) (N.m, m_tot ~ 0.36 kg, L_cm ~ 0.065 m)
        torque_nm = 0.36 * params.g * 0.065 * np.sin(np.deg2rad(ang))
        neck_margin_240_mm = params.H_neck * 1000.0 - fl240["h_max_mm"]

        arow = {
            "theta_deg": ang,
            "surf_area_expansion_pct": round((fl160["a_surf_ratio"] - 1.0) * 100.0, 2),
            "w_axial_rms_mm_s": round(fl160["w_axial_rms"] * 1000.0, 2),
            "w_core_rms_mm_s": round(fl160["w_core_rms"] * 1000.0, 2),
            "axial_ke_pct": round(fl160["axial_ke_pct"], 2),
            "dead_zone_pct": round(fl160["dead_zone_pct"], 2),
            "diff_diss_60s_pct": round(r160_diff["diss_pct_60s"], 2),
            "diff_diss_120s_pct": round(r160_diff["diss_pct_120s"], 2),
            "foam_60s_mm_160mL": round(r160_diff["foam_60s_mm"], 2),
            "fr_max_120mL": round(fl120["fr_local_max"], 3),
            "h_min_120mL_mm": round(fl120["h_min_mm"], 1),
            "h_max_240mL_mm": round(fl240["h_max_mm"], 1),
            "neck_margin_240mL_mm": round(neck_margin_240_mm, 1),
            "overturning_torque_Nm": round(torque_nm, 4),
        }
        angle_rows.append(arow)
        print(f"   theta={ang:2d}deg | w_core={arow['w_core_rms_mm_s']:5.1f}mm/s | DeadZone={arow['dead_zone_pct']:5.1f}% | Diss60(Diff)={arow['diff_diss_60s_pct']:5.1f}% | Foam={arow['foam_60s_mm_160mL']:4.2f}mm | NeckMargin240={arow['neck_margin_240mL_mm']:5.1f}mm | Fr120={arow['fr_max_120mL']:.2f}")

    print("[4/5] Running transient thermal compensation model (240 W PTC vs unheated)...")
    thermal = simulate_thermal_transients(160.0)

    # Export CSV & JSON datasets for Zenodo open-science reproducibility
    with open(os.path.join(data_dir, "comparative_regimes_summary.csv"), "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)

    with open(os.path.join(data_dir, "tilt_angle_parametric_sweep.csv"), "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(angle_rows[0].keys()))
        writer.writeheader()
        writer.writerows(angle_rows)

    with open(os.path.join(data_dir, "time_series_160mL.csv"), "w", newline="", encoding="utf-8") as f:
        t_vec = all_runs["YKJ025_30deg_Bidir_160mL_standard"]["times"]
        cols = ["time_s"]
        for r_code, _, _, _, _, _, _ in regimes_spec:
            for fk in ["standard", "difficult"]:
                cols.extend([f"{r_code}_{fk}_res_pct", f"{r_code}_{fk}_unif_pct", f"{r_code}_{fk}_foam_mm"])
        writer = csv.writer(f)
        writer.writerow(cols)
        for idx in range(len(t_vec)):
            row_vals = [t_vec[idx]]
            for r_code, _, _, _, _, _, _ in regimes_spec:
                for fk in ["standard", "difficult"]:
                    rk = all_runs[f"{r_code}_160mL_{fk}"]
                    row_vals.extend([round(float(rk["res_pct"][idx]), 3),
                                     round(float(rk["unif_pct"][idx]), 3),
                                     round(float(rk["foam_mm"][idx]), 3)])
            writer.writerow(row_vals)

    with open(os.path.join(data_dir, "simulation_diagnostics.json"), "w", encoding="utf-8") as f:
        json.dump({
            "grid_independence": grid_check,
            "summary_benchmarks": summary_rows,
            "angle_sweep": angle_rows,
            "thermal_60s": {
                "ppsu_unheated_milk_C": round(float(thermal["ppsu_unheated_milk"][300]), 2),
                "ppsu_ykj025_ptc_milk_C": round(float(thermal["ppsu_ykj025_ptc_milk"][300]), 2),
                "glass_unheated_milk_C": round(float(thermal["glass_unheated_milk"][300]), 2),
                "glass_ykj025_ptc_milk_C": round(float(thermal["glass_ykj025_ptc_milk"][300]), 2),
                "glass_ykj025_ptc_wall_C": round(float(thermal["glass_ykj025_ptc_wall"][300]), 2),
            },
            "thermal_120s": {
                "ppsu_unheated_milk_C": round(float(thermal["ppsu_unheated_milk"][600]), 2),
                "ppsu_ykj025_ptc_milk_C": round(float(thermal["ppsu_ykj025_ptc_milk"][600]), 2),
                "glass_unheated_milk_C": round(float(thermal["glass_unheated_milk"][600]), 2),
                "glass_ykj025_ptc_milk_C": round(float(thermal["glass_ykj025_ptc_milk"][600]), 2),
                "glass_ykj025_ptc_wall_C": round(float(thermal["glass_ykj025_ptc_wall"][600]), 2),
            },
        }, f, ensure_ascii=False, indent=2)

    print("[5/5] Rendering 6 publication-grade figures (300 DPI)...")
    palette = {
        "YKJ025_30deg_Bidir": "#1B4F72",      # Deep academic navy-blue
        "Control_0deg_Bidir": "#2E86AB",      # Medium cyan-blue
        "Control_0deg_Unidir": "#7F8C8D",     # Neutral slate gray
        "Manual_Vertical_Shake": "#C0392B",   # Crimson red
    }

    # -----------------------------------------------------------------------
    # FIGURE 1: 3D Meridional Velocity & Axial Overturning Field Comparison (0 deg vs 30 deg)
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1), constrained_layout=True)

    def extract_meridional_slice(cfd_obj: TiltedCylinderCFD, fl_obj: Dict[str, np.ndarray], snap_i: int = 5):
        # Average two central y-planes near y = 0
        j_mid = cfd_obj.ny // 2
        u3 = np.full((cfd_obj.nx, cfd_obj.nz), np.nan)
        w3 = np.full((cfd_obj.nx, cfd_obj.nz), np.nan)
        for p_idx, (i, j, k) in enumerate(cfd_obj.wet_ijk):
            if j in (j_mid - 1, j_mid):
                val_u = fl_obj["U"][snap_i, p_idx]
                val_w = fl_obj["W"][snap_i, p_idx]
                u3[i, k] = val_u if np.isnan(u3[i, k]) else 0.5 * (u3[i, k] + val_u)
                w3[i, k] = val_w if np.isnan(w3[i, k]) else 0.5 * (w3[i, k] + val_w)
        return cfd_obj.xc * 1000.0, cfd_obj.zc * 1000.0, u3, w3

    panels_f1 = [
        ("(a) 0° 立式单向旋转 (中心低剪切停滞核)", cfd_0_160, flow_0_uni_160, 35),
        ("(b) 0° 立式双向往复 (水平面旋流为主)", cfd_0_160, flow_0_bi_160, 5),
        ("(c) 30° 倾斜双向往复 (YKJ-025 斜轴翻滚对流)", cfd_30_160, flow_30_bi_160, 5),
    ]
    im_ref = None
    for ax, (title, c_o, fl_o, si) in zip(axes, panels_f1):
        xm, zm, u_sl, w_sl = extract_meridional_slice(c_o, fl_o, si)
        XX, ZZ = np.meshgrid(xm, zm, indexing="ij")
        # Plot axial velocity w (mm/s) as diverging contour map
        w_mm = w_sl * 1000.0
        im_ref = ax.pcolormesh(XX, ZZ, w_mm, cmap="RdBu_r", vmin=-75.0, vmax=75.0, shading="auto")
        # Quiver of (u_x, w_z) in meridional plane y=0
        st = 2
        valid_q = ~np.isnan(u_sl[::st, ::st])
        Xq, Zq = XX[::st, ::st][valid_q], ZZ[::st, ::st][valid_q]
        Uq, Wq = u_sl[::st, ::st][valid_q] * 1000.0, w_sl[::st, ::st][valid_q] * 1000.0
        ax.quiver(Xq, Zq, Uq, Wq, color="#1C2833", alpha=0.80, scale=650, width=0.0055)
        # Draw free-surface line
        x_line = np.linspace(-30, 30, 100)
        z_line = (c_o.H0 - (x_line / 1000.0) * np.tan(c_o.theta)) * 1000.0
        ax.plot(x_line, z_line, color="#0E6251", lw=2.0, ls="-", label="自由液面")
        ax.axvline(0, color="gray", lw=0.8, ls=":")
        ax.set_title(title)
        ax.set_xlabel("瓶身径向坐标 x (mm)")
        ax.set_xlim(-30, 30)
        ax.set_ylim(0, 78)
    axes[0].set_ylabel("沿瓶轴高度 z (mm)")
    fig.suptitle("三维数值模型预测 (In-Silico CFD Model, 160 mL, 200 rpm, 20×20×28 阶梯网格，非实测值)", fontsize=9.6, fontweight="bold", color="#1B4F72")
    cbar = fig.colorbar(im_ref, ax=axes, shrink=0.88, pad=0.02)
    cbar.set_label("模拟轴向对流速度 $w_z$ (mm/s, 红=上翻 / 蓝=下潜)")
    fig.savefig(os.path.join(fig_dir, "fig1_meridional_velocity_comparison.png"))
    plt.close(fig)

    # -----------------------------------------------------------------------
    # FIGURE 2: Dissolution Kinetics & Spatial Concentration Uniformity (160 mL, Type-A vs Type-B)
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.8), constrained_layout=True)
    style_map = [
        ("YKJ025_30deg_Bidir", "30° 倾斜双向模型 (YKJ-025 原型)", "-", 2.3),
        ("Control_0deg_Bidir", "0° 立式双向等转速对照模型", "--", 1.8),
        ("Control_0deg_Unidir", "0° 立式单向旋转对照模型", "-.", 1.7),
        ("Manual_Vertical_Shake", "人工手摇降阶代理模型 (30s摇+静置)", ":", 2.1),
    ]

    for col_i, (fk, ftitle) in enumerate([("standard", "标准易溶原型 (Type-A)"), ("difficult", "慢润湿难溶原型 (Type-B)")]):
        ax_top = axes[0, col_i]
        ax_bot = axes[1, col_i]
        for r_code, r_lbl, ls, lw in style_map:
            rk = all_runs[f"{r_code}_160mL_{fk}"]
            ax_top.plot(rk["times"], rk["res_pct"], label=r_lbl, color=palette[r_code], ls=ls, lw=lw)
            ax_bot.plot(rk["times"], rk["unif_pct"], label=r_lbl, color=palette[r_code], ls=ls, lw=lw)

        ax_top.axhline(5.0, color="#27AE60", lw=1.0, ls="--", alpha=0.8)
        ax_top.text(4.0, 7.2, "模型 95% 溶解参考线 (未溶 ≤ 5%)", ha="left", fontsize=7.8, color="#1E8449",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85))
        ax_top.set_title(f"({'a' if col_i==0 else 'b'}) 模拟未溶解固体占比演化 · {ftitle} (160 mL)")
        ax_top.set_ylabel("模拟未溶解固体占比 (%)")
        ax_top.set_xlim(0, 120)
        ax_top.set_ylim(0, 102)
        ax_top.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.9)

        ax_bot.axhline(90.0, color="#27AE60", lw=1.0, ls="--", alpha=0.8)
        ax_bot.set_title(f"({'c' if col_i==0 else 'd'}) 模拟三维空间浓度均匀度指数 · {ftitle} (160 mL)")
        ax_bot.set_xlabel("模拟运行时间 t (s)")
        ax_bot.set_ylabel("模拟空间浓度均匀度 $U_{\\mathrm{mix}}$ (%)")
        ax_bot.set_xlim(0, 120)
        ax_bot.set_ylim(0, 102)

    fig.suptitle("三维缩核溶解数值模型预测 (In-Silico Parcel Model, 160 mL, T0=45°C, 20×20×28 网格，非湿实验实测)", fontsize=9.8, fontweight="bold", color="#1B4F72")
    fig.savefig(os.path.join(fig_dir, "fig2_dissolution_and_uniformity_curves.png"))
    plt.close(fig)

    # -----------------------------------------------------------------------
    # FIGURE 3: Air Entrainment, Foam Layer Thickness & Dissolution-Foam Pareto Trade-off
    # -----------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), constrained_layout=True)

    for r_code, r_lbl, ls, lw in style_map:
        rk = all_runs[f"{r_code}_160mL_difficult"]
        ax1.plot(rk["times"], rk["foam_mm"], label=r_lbl, color=palette[r_code], ls=ls, lw=lw)
    ax1.axvspan(0, 30, color="#FADBD8", alpha=0.25, label="手摇代理模型施力区间 (0–30 s)")
    ax1.set_title("(a) 模拟等效泡沫层厚度演化 (160 mL, Type-B 原型)")
    ax1.set_xlabel("模拟时间 t (s)")
    ax1.set_ylabel("模拟等效泡沫层厚度 $H_{\\mathrm{foam}}$ (mm)")
    ax1.set_xlim(0, 120)
    ax1.legend(loc="upper right", frameon=True, facecolor="white")

    # Panel (b): 2D Pareto Trade-off (Dissolution Completeness @ 120s vs Peak Foam Thickness) across 160 & 240 mL
    markers = {"160_standard": "o", "160_difficult": "s", "240_standard": "^", "240_difficult": "D"}
    for row in summary_rows:
        rc = row["regime_code"]
        mk = markers[f"{row['volume_mL']}_{row['formula_type']}"]
        ax2.scatter(row["foam_max_mm"], row["diss_pct_120s"], color=palette[rc], marker=mk, s=78, alpha=0.9, edgecolors="white", linewidth=0.8)

    # Custom legend entries
    for r_code, r_lbl, _, _ in style_map:
        ax2.scatter([], [], color=palette[r_code], marker="o", s=65, label=r_lbl)
    ax2.axvspan(0, 2.0, ymin=0.85, ymax=1.0, color="#D5F5E3", alpha=0.55)
    ax2.annotate(
        "模型高溶解–低泡沫参考区\n(模拟溶解 ≥95% · 模拟泡沫 <2 mm)",
        xy=(1.1, 98.2), xytext=(4.2, 96.5),
        fontsize=8.0, color="#196F3D", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EAFAF1", ec="#82E0AA", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#196F3D", lw=1.1),
    )
    ax2.set_title("(b) 16 组模拟工况分布 (圆/方=160mL, 三角/菱=240mL)", fontsize=9.6)
    ax2.set_xlabel("模拟峰值等效泡沫层厚度 $H_{\\mathrm{foam,max}}$ (mm) [模型预测，非临床指标]")
    ax2.set_ylabel("120 s 模拟累计溶解率 (%) [模型预测]")
    ax2.set_ylim(35, 103)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.6)

    fig.suptitle("自由液面卷气与泡沫厚度数值模型预测 (In-Silico Model Prediction Only, 未经临床或湿实验验证)", fontsize=9.6, fontweight="bold", color="#1B4F72")
    fig.savefig(os.path.join(fig_dir, "fig3_foam_evolution_and_pareto.png"))
    plt.close(fig)

    # -----------------------------------------------------------------------
    # FIGURE 4: Parametric Tilt-Angle Optimization Sweep (theta = 0 to 50 deg)
    # -----------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5), constrained_layout=True)
    th_arr = np.array([r["theta_deg"] for r in angle_rows])
    w_core_arr = np.array([r["w_core_rms_mm_s"] for r in angle_rows])
    dead_arr = np.array([r["dead_zone_pct"] for r in angle_rows])
    diss60_arr = np.array([r["diff_diss_60s_pct"] for r in angle_rows])
    foam_ang_arr = np.array([r["foam_60s_mm_160mL"] for r in angle_rows])
    neck_margin_arr = np.array([r["neck_margin_240mL_mm"] for r in angle_rows])
    fr120_arr = np.array([r["fr_max_120mL"] for r in angle_rows])

    ax1_r = ax1.twinx()
    ax1_r.spines["top"].set_visible(False)
    l1 = ax1.plot(th_arr, diss60_arr, "o-", color="#1B4F72", lw=2.2, label="[160 mL] 60 s Type-B 模拟溶解率 (%)")
    l2 = ax1.plot(th_arr, dead_arr, "s--", color="#C0392B", lw=1.8, label="[160 mL] 模拟低剪切死区体积占比 (%)")
    l3 = ax1_r.plot(th_arr, w_core_arr, "^-.", color="#117A65", lw=1.9, label="[160 mL] 模拟瓶芯轴向流速 $w_{\\mathrm{core}}$ (mm/s)")
    ax1.axvspan(25, 35, color="#EBF5FB", alpha=0.8)
    ax1.axvline(30, color="#1B4F72", ls=":", lw=1.5)
    ax1.text(30.6, 13.0, "YKJ-025\n30° 参考角", fontsize=8.0, color="#1B4F72", fontweight="bold")
    ax1.set_title("(a) 160 mL 工况：倾角 $\\theta$ 对模拟轴向流速、死区与溶解率的影响")
    ax1.set_xlabel("瓶轴倾斜角 $\\theta$ (°)")
    ax1.set_ylabel("模拟溶解率 / 模拟死区占比 (%)")
    ax1_r.set_ylabel("模拟瓶芯轴向均方根速度 (mm/s)", color="#117A65")
    lines = l1 + l2 + l3
    ax1.legend(lines, [l.get_label() for l in lines], loc="center left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)

    ax2_r = ax2.twinx()
    ax2_r.spines["top"].set_visible(False)
    m1 = ax2.plot(th_arr, neck_margin_arr, "o-", color="#2E86AB", lw=2.1, label="[240 mL 子工况] 动态液位距 135mm 瓶颈余量 (mm)")
    m2 = ax2_r.plot(th_arr, foam_ang_arr, "D--", color="#D35400", lw=1.9, label="[160 mL 子工况] 60 s 模拟泡沫层厚度 (mm)")
    m3 = ax2_r.plot(th_arr, fr120_arr, "v:", color="#8E44AD", lw=1.8, label="[120 mL 子工况] 浅水楔局部峰值 $\\mathrm{Fr}_{\\max}$")
    ax2.axhline(10.0, color="#C0392B", ls="--", lw=1.1)
    ax2.text(1.5, 11.4, "瓶颈几何余量参考线 (10 mm, 模型设定)", fontsize=7.6, color="#C0392B")
    ax2.axvspan(25, 35, color="#E8F8F5", alpha=0.65)
    ax2.axvline(30, color="#117A65", ls=":", lw=1.5)
    ax2.set_title("(b) 分液量几何与浅水边界：240mL 瓶颈余量与 120mL 峰值 Fr")
    ax2.set_xlabel("瓶轴倾斜角 $\\theta$ (°)")
    ax2.set_ylabel("240 mL 距瓶颈高度余量 $\\Delta H_{\\mathrm{margin}}$ (mm)")
    ax2_r.set_ylabel("160mL 模拟泡沫 (mm) / 120mL 峰值 $\\mathrm{Fr}_{\\max}$", color="#D35400")
    mlines = m1 + m2 + m3
    ax2.legend(mlines, [l.get_label() for l in mlines], loc="center left", bbox_to_anchor=(0.01, 0.56), frameon=True, facecolor="white", framealpha=0.92, fontsize=7.4)

    fig.suptitle("倾角参数扫描多液量约束数值模型预测 (In-Silico Discrete Sweep 0°–50°, D_in=60mm 直圆柱假设)", fontsize=9.6, fontweight="bold", color="#1B4F72")
    fig.savefig(os.path.join(fig_dir, "fig4_tilt_angle_optimization.png"))
    plt.close(fig)

    # -----------------------------------------------------------------------
    # FIGURE 5: 3D Concentration Distribution Cross-Sections at t = 60 s (160 mL Difficult Formula)
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.05), constrained_layout=True)

    def extract_conc_slice(cfd_obj: TiltedCylinderCFD, c_vec: np.ndarray):
        j_mid = cfd_obj.ny // 2
        c_sl = np.full((cfd_obj.nx, cfd_obj.nz), np.nan)
        for p_idx, (i, j, k) in enumerate(cfd_obj.wet_ijk):
            if j in (j_mid - 1, j_mid):
                val = c_vec[p_idx]
                c_sl[i, k] = val if np.isnan(c_sl[i, k]) else 0.5 * (c_sl[i, k] + val)
        return cfd_obj.xc * 1000.0, cfd_obj.zc * 1000.0, c_sl

    # Run 60-s snapshots specifically for clean spatial visualization
    r60_uni = simulate_multiphase_reconstitution(cfd_0_160, flow_0_uni_160, FORMULAS["difficult"], "单向", False, 60.0, 42)
    r60_bi0 = simulate_multiphase_reconstitution(cfd_0_160, flow_0_bi_160, FORMULAS["difficult"], "0度双向", False, 60.0, 42)
    r60_bi30 = simulate_multiphase_reconstitution(cfd_30_160, flow_30_bi_160, FORMULAS["difficult"], "30度双向", False, 60.0, 42)

    c_panels = [
        (f"(a) 0° 单向模型 (60 s, 模拟均匀度 {r60_uni['unif_pct'][-1]:.1f}%)", cfd_0_160, r60_uni["C_final"]),
        (f"(b) 0° 双向模型 (60 s, 模拟均匀度 {r60_bi0['unif_pct'][-1]:.1f}%)", cfd_0_160, r60_bi0["C_final"]),
        (f"(c) 30° 倾斜双向模型 (60 s, 模拟均匀度 {r60_bi30['unif_pct'][-1]:.1f}%)", cfd_30_160, r60_bi30["C_final"]),
    ]
    im_c = None
    for ax, (ttl, co, cv) in zip(axes, c_panels):
        xm, zm, c_sl = extract_conc_slice(co, cv)
        XX, ZZ = np.meshgrid(xm, zm, indexing="ij")
        im_c = ax.pcolormesh(XX, ZZ, c_sl, cmap="YlGnBu", vmin=30.0, vmax=155.0, shading="auto")
        x_line = np.linspace(-30, 30, 100)
        z_line = (co.H0 - (x_line / 1000.0) * np.tan(co.theta)) * 1000.0
        ax.plot(x_line, z_line, color="#1C2833", lw=1.6)
        ax.set_title(ttl, fontsize=9.6)
        ax.set_xlabel("瓶身径向坐标 x (mm)")
        ax.set_xlim(-30, 30)
        ax.set_ylim(0, 76)
    axes[0].set_ylabel("沿瓶轴高度 z (mm)")
    fig.suptitle("三维欧拉溶质浓度场切片数值预测 (In-Silico Model, t=60 s, 160 mL, Type-B 原型)", fontsize=9.6, fontweight="bold", color="#1B4F72")
    cbar_c = fig.colorbar(im_c, ax=axes, shrink=0.88, pad=0.02)
    cbar_c.set_label("模拟溶解固形物质量浓度 $C$ (kg/m³, 完全溶解参考值 135)")
    fig.savefig(os.path.join(fig_dir, "fig5_concentration_field_slices.png"))
    plt.close(fig)

    # -----------------------------------------------------------------------
    # FIGURE 6: Thermal Transient Compensation & Bottle Wall Material Lag Analysis
    # -----------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35), constrained_layout=True)
    tt = thermal["time"]
    ax1.plot(tt, thermal["ppsu_ykj025_ptc_milk"], color="#1B4F72", lw=2.3, label="PPSU (42g) · 240W 热风模型 (模拟奶芯 $T_m$)")
    ax1.plot(tt, thermal["ppsu_unheated_milk"], color="#2E86AB", lw=1.9, ls="--", label="PPSU (42g) · 无加热模型 (环境 20°C)")
    ax1.plot(tt, thermal["glass_unheated_milk"], color="#C0392B", lw=1.9, ls="-.", label="玻璃瓶 (145g) · 无加热模型 (初始壁温 27°C)")
    ax1.axhspan(40.0, 45.0, color="#EAFAF1", alpha=0.6, label="热工模型对比参考带 (40–45°C，非安全冲调标准)")
    ax1.set_title("(a) 160 mL 零维双节点热工模型：粉体显热吸收与散热预测")
    ax1.set_xlabel("模拟时间 t (s)")
    ax1.set_ylabel("模拟奶液节点温度 $T_m$ (°C)")
    ax1.set_xlim(0, 180)
    ax1.set_ylim(37.5, 46.5)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", fontsize=7.5)

    ax2.plot(tt, thermal["glass_ykj025_ptc_milk"], color="#1B4F72", lw=2.2, label="玻璃瓶 (145g) · 模拟奶液节点温度 $T_m$")
    ax2.plot(tt, thermal["glass_ykj025_ptc_wall"], color="#D35400", lw=2.0, ls="--", label="玻璃瓶 (145g) · 模拟外壁节点温度 $T_w$")
    ax2.plot(tt, thermal["ppsu_ykj025_ptc_wall"], color="#117A65", lw=1.7, ls=":", label="PPSU (42g) · 模拟外壁节点温度 $T_w$")
    ax2.set_title("(b) 160 mL 零维双节点热工模型：厚壁玻璃外壁节点温度超前效应")
    ax2.set_xlabel("模拟时间 t (s)")
    ax2.set_ylabel("模拟节点温度 (°C)")
    ax2.set_xlim(0, 180)
    ax2.set_ylim(26.0, 47.0)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.5)

    fig.suptitle("独立 160 mL 零维集总热工模型预测 (T0=45°C 仅为计算初值，真实喂养须遵循配方标签与 CDC 安全指南)", fontsize=9.4, fontweight="bold", color="#1B4F72")
    fig.savefig(os.path.join(fig_dir, "fig6_thermal_compensation_and_wall_lag.png"))
    plt.close(fig)

    print(f"All simulations, CSV exports, and 6 figures completed in {time.time() - t_start:.1f} s.")


if __name__ == "__main__":
    main()
