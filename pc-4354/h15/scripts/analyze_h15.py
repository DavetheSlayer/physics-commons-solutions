#!/usr/bin/env python3
"""
PC-4354 Block H15 (U = 8, t = 1, t' = -0.2, n = 7/8) analysis & plotting script.

Reads DMRG torus/cylinder JSONs, finite-T DQMC torus JSON, and ED verification JSONs
from /workspace/pc4354-h15/results/, performs:
  1. Linear trunc->0 and 1/chi->0 extrapolations for every geometry
  2. Torus finite-size scaling (4x4, 8x4, 12x4) + aspect-scaled Q_L + DQMC comparison
  3. Cylinder pair-correlator decay, sign oscillations, and power-law vs exponential
     fit-window sensitivity tests (R^2, RMSE, AIC, BIC)
  4. Charge stripe (n_rung) and spin structure factor S_z(q) analysis
  5. Outputs /workspace/pc4354-h15/results/h15_analysis_summary.json and 3 PNG figures
     in /workspace/pc4354-h15/figures/.

Automatically prefers cyl_32x4_U8_tp-0.2.json once it contains chi >= 1000, falling back
to cyl_32x4_U8_tp-0.2.bak.json otherwise so it never races with a live DMRG writer.
"""

import json
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/workspace/pc4354-h15")
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def load_json(path: Path):
    with open(path, "r") as f:
        return json.load(f)


def select_cyl32_path():
    live = RES_DIR / "cyl_32x4_U8_tp-0.2.json"
    bak = RES_DIR / "cyl_32x4_U8_tp-0.2.bak.json"
    if live.exists():
        try:
            d = load_json(live)
            chis = [r["chi"] for r in d.get("records", [])]
            if any(c >= 1000 for c in chis):
                return live, "live (has chi>=1000)"
        except Exception:
            pass
    return bak, "backup (live chi=1000 still running or unavailable)"


def lin_extrap(xs, ys):
    """Ordinary least squares y = a + b*x, returning intercept a (x->0), slope b, rmse, r2."""
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    n = len(xs)
    if n == 0:
        return None
    if n == 1 or np.allclose(xs, xs[0]):
        return {
            "n_pts": int(n),
            "intercept": float(ys[-1]),
            "slope": 0.0,
            "rmse": 0.0,
            "r2": None,
        }
    A = np.vstack([np.ones(n), xs]).T
    coef, _, _, _ = np.linalg.lstsq(A, ys, rcond=None)
    a, b = float(coef[0]), float(coef[1])
    pred = a + b * xs
    resid = ys - pred
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    ss_tot = float(np.sum((ys - np.mean(ys)) ** 2))
    ss_res = float(np.sum(resid ** 2))
    r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 1e-30 else 1.0
    return {
        "n_pts": int(n),
        "intercept": a,
        "slope": b,
        "rmse": rmse,
        "r2": r2,
    }


def extrap_series(records, getter):
    """Extrapolate scalar observable getter(rec) vs max_trunc_err and vs 1/chi."""
    pts = []
    for r in sorted(records, key=lambda z: z["chi"]):
        val = getter(r)
        if val is not None and not (isinstance(val, float) and math.isnan(val)):
            pts.append((r["chi"], r["max_trunc_err"], float(val)))
    if not pts:
        return None
    chis = [p[0] for p in pts]
    truncs = [p[1] for p in pts]
    inv_chis = [1.0 / p[0] for p in pts]
    vals = [p[2] for p in pts]
    ex_t = lin_extrap(truncs, vals)
    ex_c = lin_extrap(inv_chis, vals)
    return {
        "chis": chis,
        "truncs": truncs,
        "values": vals,
        "max_chi": chis[-1],
        "max_chi_val": vals[-1],
        "extrap_trunc0": ex_t,
        "extrap_invchi0": ex_c,
        "shift_trunc0_minus_maxchi": float(ex_t["intercept"] - vals[-1]) if ex_t else None,
    }


def compute_ql_with_cutoff(cd_by_r, r_cut):
    """Compute weighted mean of Cd_conn over separations r >= r_cut - 1e-9."""
    num = 0.0
    den = 0
    for r_str, entry in cd_by_r.items():
        r_val = float(r_str)
        if r_val >= round(r_cut, 4) - 1e-9:
            cnt = int(entry["count"])
            num += entry["Cd_conn"] * cnt
            den += cnt
    return float(num / den) if den > 0 else None


def fit_decay_window(dx_list, y_abs_list):
    """
    Compare power-law |C(r)| = A * r^(-K_sc) vs exponential |C(r)| = A * exp(-r/xi)
    in log-space on positive |C(r)| values.
    """
    pairs = [(float(r), float(y)) for r, y in zip(dx_list, y_abs_list) if r > 0 and y > 1e-18]
    n = len(pairs)
    if n < 3:
        return None
    r = np.array([p[0] for p in pairs])
    log_y = np.log(np.array([p[1] for p in pairs]))
    log_r = np.log(r)
    k = 2  # parameters (intercept, slope)

    # Power-law: log_y = c0 - K_sc * log_r
    Ap = np.vstack([np.ones(n), -log_r]).T
    cp, _, _, _ = np.linalg.lstsq(Ap, log_y, rcond=None)
    pred_p = Ap @ cp
    rss_p = float(np.sum((log_y - pred_p) ** 2))
    rmse_p = float(np.sqrt(rss_p / n))
    ss_tot = float(np.sum((log_y - np.mean(log_y)) ** 2))
    r2_p = float(1.0 - rss_p / ss_tot) if ss_tot > 1e-30 else 0.0
    aic_p = float(n * math.log(max(rss_p / n, 1e-300)) + 2 * k)
    bic_p = float(n * math.log(max(rss_p / n, 1e-300)) + k * math.log(n))

    # Exponential: log_y = c0 - (1/xi) * r
    Ae = np.vstack([np.ones(n), -r]).T
    ce, _, _, _ = np.linalg.lstsq(Ae, log_y, rcond=None)
    pred_e = Ae @ ce
    rss_e = float(np.sum((log_y - pred_e) ** 2))
    rmse_e = float(np.sqrt(rss_e / n))
    r2_e = float(1.0 - rss_e / ss_tot) if ss_tot > 1e-30 else 0.0
    aic_e = float(n * math.log(max(rss_e / n, 1e-300)) + 2 * k)
    bic_e = float(n * math.log(max(rss_e / n, 1e-300)) + k * math.log(n))

    inv_xi = float(ce[1])
    xi = float(1.0 / inv_xi) if inv_xi > 1e-12 else float("inf")
    delta_aic = aic_p - aic_e  # > 0 => exponential preferred; < 0 => power-law preferred

    return {
        "n_pts": n,
        "r_min": float(r.min()),
        "r_max": float(r.max()),
        "power_law": {
            "A": float(math.exp(cp[0])),
            "K_sc": float(cp[1]),
            "r2_log": r2_p,
            "rmse_log": rmse_p,
            "aic": aic_p,
            "bic": bic_p,
        },
        "exponential": {
            "A": float(math.exp(ce[0])),
            "inv_xi": inv_xi,
            "xi": xi,
            "r2_log": r2_e,
            "rmse_log": rmse_e,
            "aic": aic_e,
            "bic": bic_e,
        },
        "delta_aic_pow_minus_exp": float(delta_aic),
        "preferred": "exponential" if delta_aic > 0 else "power_law",
    }


def analyze_stripes(n_rung, bc_x):
    arr = np.asarray(n_rung, dtype=float)
    Lx = len(arr)
    interior = arr[2:-2] if (bc_x == "open" and Lx >= 8) else arr
    mean_all = float(np.mean(arr))
    amp_all = float(0.5 * (np.max(arr) - np.min(arr)))
    amp_int = float(0.5 * (np.max(interior) - np.min(interior)))
    centered = interior - np.mean(interior)
    m = len(centered)
    freqs = np.fft.rfftfreq(m, d=1.0)
    spec = np.abs(np.fft.rfft(centered))
    if len(spec) > 1:
        idx = int(np.argmax(spec[1:]) + 1)
        dom_freq = float(freqs[idx])
        dom_wavelength = float(1.0 / dom_freq) if dom_freq > 0 else None
        dom_q_over_pi = float(2.0 * dom_freq)
    else:
        dom_freq, dom_wavelength, dom_q_over_pi = 0.0, None, 0.0
    return {
        "Lx": Lx,
        "mean": mean_all,
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
        "amp_all": amp_all,
        "amp_interior": amp_int,
        "interior_min": float(np.min(interior)),
        "interior_max": float(np.max(interior)),
        "dominant_wavelength": dom_wavelength,
        "dominant_q_over_pi": dom_q_over_pi,
    }


def main():
    cyl32_path, cyl32_source = select_cyl32_path()
    geom_files = {
        "torus_4x4": RES_DIR / "torus_4x4_U8_tp-0.2.json",
        "torus_8x4": RES_DIR / "torus_8x4_U8_tp-0.2.json",
        "torus_12x4": RES_DIR / "torus_12x4_U8_tp-0.2.json",
        "cyl_16x4": RES_DIR / "cyl_16x4_U8_tp-0.2.json",
        "cyl_24x4": RES_DIR / "cyl_24x4_U8_tp-0.2.json",
        "cyl_32x4": cyl32_path,
    }

    raw = {k: load_json(p) for k, p in geom_files.items()}
    dqmc = load_json(RES_DIR / "dqmc_tori_U8_tp-0.2.json")
    ed43 = load_json(RES_DIR / "ed_4x3_22.json")
    dmrg43 = load_json(RES_DIR / "dmrg_4x3_22.json")
    v3x3_u0c = load_json(RES_DIR / "verify_3x3_torus_U0_closed.json")

    summary = {
        "metadata": {
            "U": 8.0,
            "t": 1.0,
            "tp": -0.2,
            "n_target": 0.875,
            "cyl_32x4_source": str(cyl32_path),
            "cyl_32x4_note": cyl32_source,
        },
        "verification": {
            "4x3_cyl_ED_vs_DMRG_chi150": {
                "abs_dE0": abs(ed43["E0"] - dmrg43["records"][-1]["E0"]),
                "abs_dP_L": abs(ed43["P_L"] - dmrg43["records"][-1]["P_L"]),
                "abs_dP_L_conn": abs(ed43["P_L_conn"] - dmrg43["records"][-1]["P_L_conn"]),
                "abs_dCd_conn_00": abs(ed43["Cd_conn_00"] - dmrg43["records"][-1]["Cd_conn_00"]),
            },
            "3x3_torus_U0_closed_Wick_max_abs_Cd_conn": v3x3_u0c["records"][0]["max_abs_Cd_conn"],
            "dqmc_4x4_U0_Wick_abs_P_L_conn": abs(dqmc["u0_sanity"]["P_L_conn"]),
            "dqmc_4x4_U0_Wick_abs_Q_L": abs(dqmc["u0_sanity"]["Q_L"]),
        },
        "geometries": {},
        "torus_scaling": {},
        "dqmc_tori": [],
        "cylinder_decay_fits": {},
        "stripes_and_spin": {},
    }

    # 1. Per-geometry extrapolations
    for name, d in raw.items():
        params = d["params"]
        recs = sorted(d["records"], key=lambda z: z["chi"])
        Lx, Ly = params["Lx"], params["Ly"]
        N = Lx * Ly
        is_torus = (params["bc_x"] == "periodic" and params["bc_y"] == "periodic")

        g_out = {
            "Lx": Lx,
            "Ly": Ly,
            "N": N,
            "bc_x": params["bc_x"],
            "bc_y": params["bc_y"],
            "chis_available": [r["chi"] for r in recs],
            "E_per_site": extrap_series(recs, lambda r: r["E_per_site"]),
            "P_L": extrap_series(recs, lambda r: r["P_L"]),
            "P_L_conn": extrap_series(recs, lambda r: r["P_L_conn"]),
            "Q_L": extrap_series(recs, lambda r: r["Q_L"]) if is_torus else None,
            "Cd_by_dx_extrap": {},
        }

        if is_torus:
            r_cut_lx = Lx / (2.0 * math.sqrt(2.0))
            r_cut_leff = math.sqrt(Lx * Ly) / (2.0 * math.sqrt(2.0))
            g_out["Q_L_rcut_Lx"] = extrap_series(recs, lambda r: compute_ql_with_cutoff(r["Cd_by_r"], r_cut_lx))
            g_out["Q_L_rcut_Leff"] = extrap_series(recs, lambda r: compute_ql_with_cutoff(r["Cd_by_r"], r_cut_leff))
            g_out["r_cut_min"] = min(Lx, Ly) / (2.0 * math.sqrt(2.0))
            g_out["r_cut_Lx"] = r_cut_lx
            g_out["r_cut_Leff"] = r_cut_leff

        all_dxs = sorted(int(k) for k in recs[-1]["Cd_by_dx"].keys())
        for dx in all_dxs:
            k = str(dx)
            g_out["Cd_by_dx_extrap"][k] = {
                "Cd": extrap_series(recs, lambda r, k=k: r["Cd_by_dx"][k]["Cd"] if k in r["Cd_by_dx"] else None),
                "Cd_conn": extrap_series(recs, lambda r, k=k: r["Cd_by_dx"][k]["Cd_conn"] if k in r["Cd_by_dx"] else None),
            }

        summary["geometries"][name] = g_out

        summary["stripes_and_spin"][name] = {
            "by_chi": {
                str(r["chi"]): {
                    "stripes": analyze_stripes(r["n_rung"], params["bc_x"]),
                    "spin_sf": r["spin_sf"],
                }
                for r in recs
            }
        }

    # 2. DQMC torus summary
    for rec in dqmc["records"]:
        N = rec["Lx"] * rec["Ly"]
        summary["dqmc_tori"].append({
            "label": f"{rec['Lx']}x{rec['Ly']}_b{rec['beta']}",
            "Lx": rec["Lx"],
            "Ly": rec["Ly"],
            "N": N,
            "beta": rec["beta"],
            "n": rec["n"],
            "n_err": rec["n_err"],
            "sgn": rec["sgn"],
            "sgn_err": rec["sgn_err"],
            "E_per_site": rec["E_per_site"],
            "E_per_site_err": rec["E_per_site_err"],
            "P_L": rec["P_L"],
            "P_L_err": rec["P_L_err"],
            "P_L_times_N": rec["P_L"] * N,
            "P_L_conn": rec["P_L_conn"],
            "P_L_conn_err": rec["P_L_conn_err"],
            "Q_L": rec["Q_L"],
            "Q_L_err": rec["Q_L_err"],
            "S_pipi": rec["S_pipi"],
            "S_pipi_err": rec["S_pipi_err"],
        })

    # 3. Torus finite-size scaling (4x4, 8x4, 12x4)
    torus_names = ["torus_4x4", "torus_8x4", "torus_12x4"]
    invN_all = [1.0 / summary["geometries"][t]["N"] for t in torus_names]
    invLx_all = [1.0 / summary["geometries"][t]["Lx"] for t in torus_names]

    for obs_key in ["P_L", "P_L_conn", "Q_L", "Q_L_rcut_Lx", "Q_L_rcut_Leff"]:
        vals_chi1000 = [summary["geometries"][t][obs_key]["max_chi_val"] for t in torus_names]
        vals_trunc0 = [summary["geometries"][t][obs_key]["extrap_trunc0"]["intercept"] for t in torus_names]
        summary["torus_scaling"][obs_key] = {
            "chi1000_values": dict(zip(torus_names, vals_chi1000)),
            "trunc0_values": dict(zip(torus_names, vals_trunc0)),
            "fit_vs_invN_all3_chi1000": lin_extrap(invN_all, vals_chi1000),
            "fit_vs_invN_drop4x4_chi1000": lin_extrap(invN_all[1:], vals_chi1000[1:]),
            "fit_vs_invN_all3_trunc0": lin_extrap(invN_all, vals_trunc0),
            "fit_vs_invN_drop4x4_trunc0": lin_extrap(invN_all[1:], vals_trunc0[1:]),
            "fit_vs_invLx_all3_chi1000": lin_extrap(invLx_all, vals_chi1000),
            "fit_vs_invLx_drop4x4_chi1000": lin_extrap(invLx_all[1:], vals_chi1000[1:]),
        }

    # 4. Cylinder pair-correlator decay & fit-window sensitivity
    cyl_names = ["cyl_16x4", "cyl_24x4", "cyl_32x4"]
    windows = [(2, 8), (3, 8), (2, 10), (3, 10), (4, 10), (4, 12), (5, 12), (6, 14), (3, 16)]

    for cname in cyl_names:
        recs = sorted(raw[cname]["records"], key=lambda z: z["chi"])
        c_fits = {"sign_structure": {}, "windows_by_chi": {}, "windows_trunc0": {}}

        for r in recs:
            chi_str = str(r["chi"])
            dxs = sorted(int(k) for k in r["Cd_by_dx"].keys())
            vals_signed = [r["Cd_by_dx"][str(dx)]["Cd_conn"] for dx in dxs]
            signs_ge2 = [1 if v >= 0 else -1 for dx, v in zip(dxs, vals_signed) if dx >= 2]
            flips = sum(1 for i in range(len(signs_ge2) - 1) if signs_ge2[i] != signs_ge2[i + 1])
            c_fits["sign_structure"][chi_str] = {
                "dx_ge2_signs": "".join("+" if s > 0 else "-" for s in signs_ge2),
                "n_sign_flips_dx_ge2": flips,
            }

            w_out = {}
            for wmin, wmax in windows:
                sel_dx = [dx for dx in dxs if wmin <= dx <= wmax]
                if len(sel_dx) < 3 or sel_dx[-1] < wmax:
                    continue
                sel_y = [abs(r["Cd_by_dx"][str(dx)]["Cd_conn"]) for dx in sel_dx]
                res = fit_decay_window(sel_dx, sel_y)
                if res:
                    w_out[f"[{wmin},{wmax}]"] = res
            c_fits["windows_by_chi"][chi_str] = w_out

        cd_ex = summary["geometries"][cname]["Cd_by_dx_extrap"]
        dxs_ex = sorted(int(k) for k in cd_ex.keys())
        for wmin, wmax in windows:
            sel_dx = [dx for dx in dxs_ex if wmin <= dx <= wmax]
            if len(sel_dx) < 3 or sel_dx[-1] < wmax:
                continue
            sel_y = [abs(cd_ex[str(dx)]["Cd_conn"]["extrap_trunc0"]["intercept"]) for dx in sel_dx]
            res = fit_decay_window(sel_dx, sel_y)
            if res:
                c_fits["windows_trunc0"][f"[{wmin},{wmax}]"] = res

        summary["cylinder_decay_fits"][cname] = c_fits

    # Pooled cylinder fits
    pooled = {}
    for target_chi in [500, 1000]:
        for subset_label, subset in [("all_cyls", cyl_names), ("drop_16x4", ["cyl_24x4", "cyl_32x4"])]:
            avail = []
            for cn in subset:
                recs = [r for r in raw[cn]["records"] if r["chi"] == target_chi]
                if recs:
                    avail.append((cn, recs[0]))
            if not avail:
                continue
            p_res = {"geometries_included": [a[0] for a in avail], "windows": {}}
            for wmin, wmax in [(2, 8), (3, 10), (4, 12)]:
                xs, ys = [], []
                for cn, r in avail:
                    for dx_str, entry in r["Cd_by_dx"].items():
                        dx = int(dx_str)
                        if wmin <= dx <= wmax:
                            xs.append(dx)
                            ys.append(abs(entry["Cd_conn"]))
                fit = fit_decay_window(xs, ys)
                if fit:
                    p_res["windows"][f"[{wmin},{wmax}]"] = fit
            pooled[f"chi{target_chi}_{subset_label}"] = p_res
    summary["cylinder_decay_fits"]["pooled"] = pooled

    out_json = RES_DIR / "h15_analysis_summary.json"
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)

    # =========================================================================
    # FIGURES
    # =========================================================================
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.2,
        "figure.dpi": 180,
    })

    # --- Figure 1: Torus & DQMC Scaling ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    t_invN = np.array([1.0 / summary["geometries"][t]["N"] for t in torus_names])
    t_labels = ["4×4", "8×4", "12×4"]

    ax = axes[0]
    p_1000 = [summary["geometries"][t]["P_L"]["max_chi_val"] for t in torus_names]
    p_tr0 = [summary["geometries"][t]["P_L"]["extrap_trunc0"]["intercept"] for t in torus_names]
    pc_1000 = [summary["geometries"][t]["P_L_conn"]["max_chi_val"] for t in torus_names]
    pc_tr0 = [summary["geometries"][t]["P_L_conn"]["extrap_trunc0"]["intercept"] for t in torus_names]

    ax.plot(t_invN, p_1000, "o-", color="#1f77b4", label=r"DMRG $P_L$ ($\chi=1000$)")
    ax.plot(t_invN, p_tr0, "s--", color="#1f77b4", alpha=0.6, label=r"DMRG $P_L$ ($\epsilon\to 0$)")
    ax.plot(t_invN, pc_1000, "o-", color="#d62728", label=r"DMRG $P_L^{\mathrm{conn}}$ ($\chi=1000$)")
    ax.plot(t_invN, pc_tr0, "s--", color="#d62728", alpha=0.6, label=r"DMRG $P_L^{\mathrm{conn}}$ ($\epsilon\to 0$)")

    for beta, marker, col in [(2.0, "^", "#2ca02c"), (3.0, "v", "#9467bd")]:
        dpts = [r for r in summary["dqmc_tori"] if abs(r["beta"] - beta) < 1e-6]
        xs = [1.0 / r["N"] for r in dpts]
        ax.errorbar(xs, [r["P_L"] for r in dpts], yerr=[r["P_L_err"] for r in dpts],
                    fmt=marker, color=col, capsize=3, label=rf"DQMC $P_L$ ($\beta={beta:.0f}$)")
        ax.errorbar(xs, [r["P_L_conn"] for r in dpts], yerr=[r["P_L_conn_err"] for r in dpts],
                    fmt=marker, mfc="none", color=col, capsize=3, label=rf"DQMC $P_L^{{\mathrm{{conn}}}}$ ($\beta={beta:.0f}$)")

    ax.set_xlabel(r"$1/N$")
    ax.set_ylabel(r"$P_L$, $P_L^{\mathrm{conn}}$")
    ax.set_title(r"(a) Torus $P_L$ & $P_L^{\mathrm{conn}}$ vs $1/N$")
    ax.set_xlim(0, 0.07)
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.25)
    ax.legend(ncol=1, fontsize=7.3, loc="upper left")

    ax = axes[1]
    q_1000 = [summary["geometries"][t]["Q_L"]["max_chi_val"] for t in torus_names]
    q_tr0 = [summary["geometries"][t]["Q_L"]["extrap_trunc0"]["intercept"] for t in torus_names]
    q_lx = [summary["geometries"][t]["Q_L_rcut_Lx"]["max_chi_val"] for t in torus_names]

    ax.axhline(0.0, color="k", lw=0.8, ls=":")
    ax.plot(t_invN, np.array(q_1000) * 1e4, "o-", color="#1f77b4", label=r"DMRG $Q_L$ ($\chi=1000$, $r\geq\sqrt{2}$)")
    ax.plot(t_invN, np.array(q_tr0) * 1e4, "s--", color="#1f77b4", alpha=0.6, label=r"DMRG $Q_L$ ($\epsilon\to 0$)")
    ax.plot(t_invN, np.array(q_lx) * 1e4, "D:", color="#ff7f0e", label=r"DMRG $Q_L$ ($r\geq L_x/2\sqrt{2}$)")
    for beta, marker, col in [(2.0, "^", "#2ca02c"), (3.0, "v", "#9467bd")]:
        dpts = [r for r in summary["dqmc_tori"] if abs(r["beta"] - beta) < 1e-6]
        xs = [1.0 / r["N"] for r in dpts]
        ax.errorbar(xs, [r["Q_L"] * 1e4 for r in dpts], yerr=[r["Q_L_err"] * 1e4 for r in dpts],
                    fmt=marker, color=col, capsize=3, label=rf"DQMC $Q_L$ ($\beta={beta:.0f}$)")
    for x, y, lbl in zip(t_invN, np.array(q_1000) * 1e4, t_labels):
        ax.annotate(lbl, (x, y), textcoords="offset points", xytext=(4, 5), fontsize=8)
    ax.set_xlabel(r"$1/N$")
    ax.set_ylabel(r"$Q_L \times 10^4$")
    ax.set_title(r"(b) Torus $Q_L$ vs $1/N$ (DMRG & DQMC)")
    ax.set_xlim(0, 0.07)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.3, loc="lower left")

    ax = axes[2]
    ax.axhline(0.0, color="k", lw=0.8, ls=":")
    colors_t = {"torus_4x4": "#d62728", "torus_8x4": "#1f77b4", "torus_12x4": "#2ca02c"}
    for t, lbl in zip(torus_names, t_labels):
        qinfo = summary["geometries"][t]["Q_L"]
        ts = np.array(qinfo["truncs"]) * 1e3
        vs = np.array(qinfo["values"]) * 1e4
        ex = qinfo["extrap_trunc0"]
        ax.plot(ts, vs, "o-", color=colors_t[t], label=f"{lbl} torus")
        xline = np.linspace(0, max(ts), 20)
        yline = (ex["intercept"] + ex["slope"] * (xline * 1e-3)) * 1e4
        ax.plot(xline, yline, "--", color=colors_t[t], alpha=0.5)
        ax.plot(0, ex["intercept"] * 1e4, "*", ms=8, color=colors_t[t])
    ax.set_xlabel(r"Max truncation error $\epsilon \times 10^3$")
    ax.set_ylabel(r"$Q_L \times 10^4$")
    ax.set_title(r"(c) $Q_L$ Convergence vs Truncation Error")
    ax.set_xlim(-0.1, 3.6)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_tori_and_dqmc_scaling.png", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: Cylinder Pair-Correlator Decay & Fit-Window Sensitivity ---
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    cyl_colors = {"cyl_16x4": "#1f77b4", "cyl_24x4": "#d62728", "cyl_32x4": "#2ca02c"}
    cyl_labels = {"cyl_16x4": "16×4", "cyl_24x4": "24×4", "cyl_32x4": "32×4"}

    ax = axes[0]
    for cn in cyl_names:
        recs = sorted(raw[cn]["records"], key=lambda z: z["chi"])
        for r in recs:
            if r["chi"] not in (500, 1000):
                continue
            ls = "--" if r["chi"] == 500 else "-"
            alpha = 0.55 if r["chi"] == 500 else 0.95
            dxs = [int(k) for k in sorted(r["Cd_by_dx"].keys(), key=int) if int(k) >= 1]
            vals = [r["Cd_by_dx"][str(dx)]["Cd_conn"] for dx in dxs]
            abs_v = [max(abs(v), 1e-16) for v in vals]
            ax.plot(dxs, abs_v, ls, color=cyl_colors[cn], alpha=alpha,
                    label=f"{cyl_labels[cn]} ($\\chi={r['chi']}$)")
            pos_x = [x for x, v in zip(dxs, vals) if v >= 0]
            pos_y = [abs(v) for v in vals if v >= 0]
            neg_x = [x for x, v in zip(dxs, vals) if v < 0]
            neg_y = [abs(v) for v in vals if v < 0]
            ax.plot(pos_x, pos_y, "o", ms=4.5, color=cyl_colors[cn], alpha=alpha)
            ax.plot(neg_x, neg_y, "o", ms=4.5, mfc="white", mec=cyl_colors[cn], alpha=alpha)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Separation $\Delta x$")
    ax.set_ylabel(r"$|C_d^{\mathrm{conn}}(\Delta x)|$")
    ax.set_title(r"(a) Log–Log Decay (filled: $+$, open: $-$)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=7.6, loc="lower left")

    ax = axes[1]
    for cn in cyl_names:
        r = sorted(raw[cn]["records"], key=lambda z: z["chi"])[-1]
        dxs = [int(k) for k in sorted(r["Cd_by_dx"].keys(), key=int) if int(k) >= 1]
        vals = [abs(r["Cd_by_dx"][str(dx)]["Cd_conn"]) for dx in dxs]
        ax.plot(dxs, vals, "o-", ms=4, color=cyl_colors[cn],
                label=f"{cyl_labels[cn]} ($\\chi={r['chi']}$)")

    fit24 = summary["cylinder_decay_fits"]["cyl_24x4"]["windows_by_chi"]["1000"]
    if "[2,10]" in fit24:
        f = fit24["[2,10]"]
        xx = np.linspace(2, 12, 80)
        ax.plot(xx, f["exponential"]["A"] * np.exp(-xx / f["exponential"]["xi"]),
                "k--", lw=1.4, label=rf"Exp [2,10]: $\xi={f['exponential']['xi']:.2f}$")
        ax.plot(xx, f["power_law"]["A"] * (xx ** (-f["power_law"]["K_sc"])),
                "k:", lw=1.5, label=rf"Pow [2,10]: $K_{{\mathrm{{sc}}}}={f['power_law']['K_sc']:.1f}$")
    ax.set_yscale("log")
    ax.set_xlabel(r"Separation $\Delta x$")
    ax.set_ylabel(r"$|C_d^{\mathrm{conn}}(\Delta x)|$")
    ax.set_title(r"(b) Semi-Log Decay & 24×4 ($\chi=1000$) Fits")
    ax.set_xlim(0.5, 18)
    ax.set_ylim(1e-12, 5e-3)
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=7.4, loc="lower left")

    ax = axes[2]
    win_keys = ["[2,8]", "[3,8]", "[2,10]", "[3,10]", "[4,10]", "[4,12]", "[5,12]"]
    x_pos = np.arange(len(win_keys))
    width = 0.25
    chi32 = sorted(raw["cyl_32x4"]["records"], key=lambda z: z["chi"])[-1]["chi"]
    series_cfg = [
        ("cyl_16x4", "1000", "16×4 χ=1000", "#1f77b4", -width),
        ("cyl_24x4", "1000", "24×4 χ=1000", "#d62728", 0.0),
        ("cyl_32x4", str(chi32), f"32×4 χ={chi32}", "#2ca02c", width),
    ]
    ax.axhline(0.0, color="k", lw=0.9)
    for cn, chi_s, lbl, col, offset in series_cfg:
        wdict = summary["cylinder_decay_fits"][cn]["windows_by_chi"].get(chi_s, {})
        vals = [wdict[w]["delta_aic_pow_minus_exp"] if w in wdict else np.nan for w in win_keys]
        ax.bar(x_pos + offset, vals, width=width, color=col, alpha=0.85, label=lbl)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(win_keys, rotation=30, ha="right", fontsize=8.5)
    ax.set_ylabel(r"$\Delta\mathrm{AIC} = \mathrm{AIC}_{\mathrm{pow}} - \mathrm{AIC}_{\mathrm{exp}}$")
    ax.set_title(r"(c) Model Preference ($>0$: Exp, $<0$: Power-Law)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.6)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_cylinder_pair_decay.png", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 3: Charge Stripes & Spin Structure Factor ---
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.6))

    ax = axes[0]
    ax.axhline(0.875, color="k", ls=":", lw=0.9, label=r"Mean $n = 7/8$")
    for cn, col in [("cyl_16x4", "#1f77b4"), ("cyl_24x4", "#d62728"), ("cyl_32x4", "#2ca02c")]:
        r = sorted(raw[cn]["records"], key=lambda z: z["chi"])[-1]
        nr = r["n_rung"]
        xs = np.arange(len(nr))
        ax.plot(xs, nr, "o-", ms=3.5, color=col, label=f"{cyl_labels[cn]} cyl ($\\chi={r['chi']}$)")
    for tn, col, ls in [("torus_8x4", "#ff7f0e", "--"), ("torus_12x4", "#9467bd", "--")]:
        r = sorted(raw[tn]["records"], key=lambda z: z["chi"])[-1]
        nr = r["n_rung"]
        ax.plot(np.arange(len(nr)), nr, "s" + ls, ms=3.5, color=col, alpha=0.8,
                label=f"{tn.replace('torus_','')} torus ($\\chi={r['chi']}$)")
    ax.set_xlabel("Rung index $x$")
    ax.set_ylabel(r"Rung density $n_{\mathrm{rung}}(x)$")
    ax.set_title(r"(a) Period-4 Half-Filled Charge Stripes ($\lambda_c = 4$)")
    ax.set_ylim(0.835, 0.920)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, ncol=2, loc="upper right")

    ax = axes[1]
    all_geoms = ["torus_4x4", "torus_8x4", "torus_12x4", "cyl_16x4", "cyl_24x4", "cyl_32x4"]
    g_labels = [
        "4×4\ntorus", "8×4\ntorus", "12×4\ntorus",
        "16×4\ncyl", "24×4\ncyl",
        f"32×4 cyl\n(χ={chi32})"
    ]
    q_keys = ["pi_pi", "3pi4_pi", "7pi8_pi", "pi_3pi4"]
    q_labels = [r"$(\pi,\pi)$", r"$(3\pi/4,\pi)$", r"$(7\pi/8,\pi)$", r"$(\pi,3\pi/4)$"]
    q_cols = ["#1f77b4", "#d62728", "#ff7f0e", "#7f7f7f"]
    x_pos = np.arange(len(all_geoms))
    w = 0.19
    for idx, (qk, ql, qc) in enumerate(zip(q_keys, q_labels, q_cols)):
        vals = [sorted(raw[g]["records"], key=lambda z: z["chi"])[-1]["spin_sf"][qk] for g in all_geoms]
        ax.bar(x_pos + (idx - 1.5) * w, vals, width=w, color=qc, label=ql)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(g_labels, fontsize=8.5)
    ax.set_ylabel(r"$S_z(\mathbf{q}) = \frac{1}{N}\sum_{i,j} e^{i\mathbf{q}\cdot(\mathbf{r}_i-\mathbf{r}_j)}\langle S_i^z S_j^z\rangle$")
    ax.set_title(r"(b) Spin Structure Factor: Antiphase Peak at $(3\pi/4, \pi)$")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8, loc="upper left")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_charge_stripes_and_spin.png", bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {out_json}")
    print(f"Wrote 3 figures to {FIG_DIR}")
    print(f"cyl_32x4 source: {cyl32_path.name} ({cyl32_source})")


if __name__ == "__main__":
    main()
