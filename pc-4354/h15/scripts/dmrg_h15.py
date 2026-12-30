#!/usr/bin/env python3
"""
Clean, self-contained TeNPy DMRG script for PC-4354 Block H15:
  2D t-t' Hubbard model (t=1, t'=-0.2, U=8, n=7/8) on cylinders and tori.

Measures:
  - Ground-state energy E, E/N, max truncation error, wall time, peak RSS
  - Charge density <n_i>, spin density <Sz_i>, spin-spin <Sz_i Sz_j>, density-density <n_i n_j>
  - Single-particle Green's functions G_up[a,b], G_dn[a,b]
  - Standardized PC-4354 site-centered singlet d-wave pair correlator:
      C_d(x, y) = <Delta_x^dag Delta_y> and Wick-subtracted C_d^{conn}(x, y)
  - P_L, Q_L (for tori) and distance-binned P_d(r), Q_d(r) (for cylinders and tori)
"""
import argparse, json, math, os, resource, time
import numpy as np
from tenpy.models.hubbard import FermiHubbardModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg


class TTPrimeHubbardModel(FermiHubbardModel):
    def init_terms(self, model_params):
        super().init_terms(model_params)
        tp = model_params.get("tp", 0.0, "real_or_array")
        if tp != 0.0:
            for u1, u2, dx in self.lat.pairs["next_nearest_neighbors"]:
                self.add_coupling(-tp, u1, "Cdu", u2, "Cu", dx, plus_hc=True)
                self.add_coupling(-tp, u1, "Cdd", u2, "Cd", dx, plus_hc=True)


def make_initial_product_state(Lx, Ly, nup, ndn, init_mode="neel_uniform"):
    """Create an initial product state with exact (nup, ndn) and zero/balanced Sz."""
    N = Lx * Ly
    n_holes = N - (nup + ndn)
    # Default: spread holes evenly across x-rungs, alternating AFM spins on occupied sites
    hole_sites = set()
    if n_holes > 0:
        if init_mode == "stripe4" and Lx >= 8:
            # Place holes in half-filled period-4 vertical stripes
            step = max(1, Lx // max(1, n_holes // max(1, Ly // 2)))
            candidates = []
            for x in range(1, Lx, max(1, Lx // max(1, (n_holes + 1) // 2))):
                for y in range(Ly):
                    candidates.append(x * Ly + y)
            for s in candidates[:n_holes]:
                hole_sites.add(s)
        # Fill any remaining holes uniformly
        if len(hole_sites) < n_holes:
            for k in range(N):
                pos = int(round((k + 0.5) * N / n_holes)) % N
                if pos not in hole_sites:
                    hole_sites.add(pos)
                if len(hole_sites) == n_holes:
                    break
            for k in range(N):
                if len(hole_sites) == n_holes:
                    break
                if k not in hole_sites:
                    hole_sites.add(k)

    occ_sites = [i for i in range(N) if i not in hole_sites]
    # Assign up/down in checkerboard pattern, then adjust to exact (nup, ndn)
    up_set = set()
    dn_set = set()
    for i in occ_sites:
        x, y = divmod(i, Ly)
        if (x + y) % 2 == 0:
            up_set.add(i)
        else:
            dn_set.add(i)
    # Rebalance to exact nup, ndn
    while len(up_set) > nup:
        s = up_set.pop()
        dn_set.add(s)
    while len(dn_set) > ndn:
        s = dn_set.pop()
        up_set.add(s)
    # If nup + ndn > len(occ_sites), add double occupancies
    for i in occ_sites:
        if len(up_set) < nup and i not in up_set:
            up_set.add(i)
        if len(dn_set) < ndn and i not in dn_set:
            dn_set.add(i)

    states = []
    for i in range(N):
        u, d = (i in up_set), (i in dn_set)
        states.append({(False, False): "empty", (True, False): "up", (False, True): "down", (True, True): "full"}[(u, d)])
    return states


def measure_bond_pair_corr(psi, b1, b2):
    """
    Exact <Delta_{b1}^dag Delta_{b2}> for singlet bond pairs
      Delta_{(i,j)} = (c_{i,up} c_{j,dn} - c_{i,dn} c_{j,up}) / sqrt(2)
      Delta_{(i,j)}^dag = (c^dag_{j,dn} c^dag_{i,up} - c^dag_{j,up} c^dag_{i,dn}) / sqrt(2)
    Uses TeNPy's expectation_value_term with autoJW=True.
    """
    i, j = b1
    k, l = b2
    terms = [
        ([("Cdd", j), ("Cdu", i), ("Cu", k), ("Cd", l)], +0.5),
        ([("Cdd", j), ("Cdu", i), ("Cd", k), ("Cu", l)], -0.5),
        ([("Cdu", j), ("Cdd", i), ("Cu", k), ("Cd", l)], -0.5),
        ([("Cdu", j), ("Cdd", i), ("Cd", k), ("Cu", l)], +0.5),
    ]
    val = 0.0
    for ops, c in terms:
        val += c * float(np.real(psi.expectation_value_term(ops, autoJW=True)))
    return val


def measure_all_pair_corrs_fast(psi, bonds, ref_bond_indices=None):
    """
    Compute <Delta_{b1}^dag Delta_{b2}> for all b1 in ref_bond_indices and all b2 in bonds.
    Uses term_correlation_function_right for non-overlapping ordered pairs (fast O(L chi^3) sweep!),
    and falls back to expectation_value_term for overlapping / reverse-ordered pairs (using Hermiticity
    when both b1, b2 are in ref_bond_indices).
    """
    nb = len(bonds)
    if ref_bond_indices is None:
        ref_bond_indices = list(range(nb))
    ref_set = set(ref_bond_indices)
    # Normalize each bond to (lo, hi) since Delta_{(i,j)} = Delta_{(j,i)}!
    norm_bonds = [(min(i, j), max(i, j)) for (i, j) in bonds]

    # Map each unique normalized bond to an index
    cache = {}

    # For each reference bond b1 = (i1, i2) with i1 < i2, group right bonds b2 = (j1, j2) with j1 > i2
    # by their relative offset d = j2 - j1! Then term_correlation_function_right handles all of them in ONE sweep!
    # Use term_correlation_function_right for ALL non-overlapping pairs (bL, bR) with i2 < j1,
    # exploiting Hermiticity <D_b1^dag D_b2> = <D_b2^dag D_b1> (real MPS) when j2 < i1!
    right_groups = {}  # (idxL, dR) -> list of (idxR, j1, orig_key1, orig_key2)
    for idx1 in ref_bond_indices:
        i1, i2 = norm_bonds[idx1]
        for idx2 in range(nb):
            if (idx1, idx2) in cache:
                continue
            j1, j2 = norm_bonds[idx2]
            if j1 > i2:
                right_groups.setdefault((idx1, j2 - j1), []).append((idx2, j1, idx1, idx2))
            elif i1 > j2:
                # Swap so left bond is idx2=(j1,j2) and right bond is idx1=(i1,i2)
                right_groups.setdefault((idx2, i2 - i1), []).append((idx1, i1, idx1, idx2))
            else:
                # Genuinely overlapping bonds: direct exact call
                val = measure_bond_pair_corr(psi, (i1, i2), (j1, j2))
                cache[(idx1, idx2)] = val
                if idx2 in ref_set:
                    cache[(idx2, idx1)] = val

    for (idxL, dR), grp in right_groups.items():
        i1, i2 = norm_bonds[idxL]
        dL = i2 - i1
        # Deduplicate right j1 positions
        j1_unique = sorted({g[1] for g in grp})
        j1_pos = {v: k for k, v in enumerate(j1_unique)}
        combos = [
            ([("Cdd", dL), ("Cdu", 0)], [("Cu", 0), ("Cd", dR)], +0.5),
            ([("Cdd", dL), ("Cdu", 0)], [("Cd", 0), ("Cu", dR)], -0.5),
            ([("Cdu", dL), ("Cdd", 0)], [("Cu", 0), ("Cd", dR)], -0.5),
            ([("Cdu", dL), ("Cdd", 0)], [("Cd", 0), ("Cu", dR)], +0.5),
        ]
        acc = np.zeros(len(j1_unique), dtype=np.float64)
        for tL, tR, coeff in combos:
            res = psi.term_correlation_function_right(tL, tR, i_L=i1, j_R=j1_unique, autoJW=True)
            acc += coeff * np.real(res)
        for (_, j1, k1, k2) in grp:
            val = float(acc[j1_pos[j1]])
            cache[(k1, k2)] = val
            if k2 in ref_set:
                cache[(k2, k1)] = val
    return cache


def measure_observables(psi, M, Lx, Ly, bc_x, bc_y, ref_x_list=None):
    t_meas = time.time()
    N = Lx * Ly
    # 1. Local densities and spin/charge correlators
    n_up = np.real(psi.expectation_value("Nu"))
    n_dn = np.real(psi.expectation_value("Nd"))
    n_tot = n_up + n_dn
    sz = 0.5 * (n_up - n_dn)

    G_up = np.real(psi.correlation_function("Cdu", "Cu", autoJW=True))
    G_dn = np.real(psi.correlation_function("Cdd", "Cd", autoJW=True))
    SzSz = np.real(psi.correlation_function("Sz", "Sz"))
    NN = np.real(psi.correlation_function("Ntot", "Ntot"))

    # 2. Valid interior sites (all 4 NN bonds exist)
    valid_sites = []
    site_nbrs = {}
    unique_bonds = []
    bond_to_idx = {}

    def get_bond_idx(a, b):
        key = (min(a, b), max(a, b))
        if key not in bond_to_idx:
            bond_to_idx[key] = len(unique_bonds)
            unique_bonds.append(key)
        return bond_to_idx[key]

    for x in range(Lx):
        for y in range(Ly):
            if bc_x == "open" and (x == 0 or x == Lx - 1):
                continue
            if bc_y == "open" and (y == 0 or y == Ly - 1):
                continue
            i = M.lat.lat2mps_idx((x, y, 0))
            nbrs = [
                (M.lat.lat2mps_idx(((x + 1) % Lx, y, 0)), +1.0),
                (M.lat.lat2mps_idx(((x - 1) % Lx, y, 0)), +1.0),
                (M.lat.lat2mps_idx((x, (y + 1) % Ly, 0)), -1.0),
                (M.lat.lat2mps_idx((x, (y - 1) % Ly, 0)), -1.0),
            ]
            b_list = [(get_bond_idx(i, nb), eta, nb) for (nb, eta) in nbrs]
            valid_sites.append((x, y, i))
            site_nbrs[i] = b_list

    # Select reference sites (all valid sites for small lattices; specified x rungs for long cylinders)
    if ref_x_list is None:
        ref_sites = valid_sites
    else:
        ref_set_x = set(ref_x_list)
        ref_sites = [s for s in valid_sites if s[0] in ref_set_x]

    ref_bond_indices = sorted({bidx for (_, _, i) in ref_sites for (bidx, _, _) in site_nbrs[i]})
    bond_cache = measure_all_pair_corrs_fast(psi, unique_bonds, ref_bond_indices=ref_bond_indices)

    # Assemble C_d(x, y) and C_d^{conn}(x, y) for (ref_sites x valid_sites)
    n_ref = len(ref_sites)
    n_val = len(valid_sites)
    Cd = np.zeros((n_ref, n_val), dtype=np.float64)
    Cd_wick = np.zeros((n_ref, n_val), dtype=np.float64)

    for a, (xa, ya, ia) in enumerate(ref_sites):
        for b, (xb, yb, ib) in enumerate(valid_sites):
            val = 0.0
            w = 0.0
            for b1, eta1, j1 in site_nbrs[ia]:
                for b2, eta2, j2 in site_nbrs[ib]:
                    fac = (eta1 * eta2) / 16.0
                    val += fac * bond_cache[(b1, b2)]
                    wb = 0.5 * (
                        G_up[ia, ib] * G_dn[j1, j2]
                        + G_up[ia, j2] * G_dn[j1, ib]
                        + G_up[j1, ib] * G_dn[ia, j2]
                        + G_up[j1, j2] * G_dn[ia, ib]
                    )
                    w += fac * wb
            Cd[a, b] = val
            Cd_wick[a, b] = w

    Cd_conn = Cd - Cd_wick

    # Distance-binned summaries
    by_dx = {}
    by_r = {}
    for a, (xa, ya, _) in enumerate(ref_sites):
        for b, (xb, yb, _) in enumerate(valid_sites):
            dx = min(abs(xa - xb), Lx - abs(xa - xb)) if bc_x == "periodic" else abs(xa - xb)
            dy = min(abs(ya - yb), Ly - abs(ya - yb)) if bc_y == "periodic" else abs(ya - yb)
            r_key = round(math.hypot(dx, dy), 4)
            by_dx.setdefault(dx, []).append((Cd[a, b], Cd_conn[a, b]))
            by_r.setdefault(r_key, []).append((Cd[a, b], Cd_conn[a, b]))

    Cd_by_dx = {int(k): {"Cd": float(np.mean([p[0] for p in v])), "Cd_conn": float(np.mean([p[1] for p in v])), "count": len(v)} for k, v in sorted(by_dx.items())}
    Cd_by_r = {str(k): {"Cd": float(np.mean([p[0] for p in v])), "Cd_conn": float(np.mean([p[1] for p in v])), "count": len(v)} for k, v in sorted(by_r.items())}

    # Torus globals P_L, Q_L (when all sites are in ref_sites)
    P_L = float(np.mean(Cd))
    P_L_conn = float(np.mean(Cd_conn))
    Q_L = None
    if bc_x == "periodic" and bc_y == "periodic":
        r_cut = min(Lx, Ly) / (2.0 * math.sqrt(2.0))
        qvals = []
        for a, (xa, ya, _) in enumerate(ref_sites):
            for b, (xb, yb, _) in enumerate(valid_sites):
                dx = min(abs(xa - xb), Lx - abs(xa - xb))
                dy = min(abs(ya - yb), Ly - abs(ya - yb))
                if math.hypot(dx, dy) >= r_cut - 1e-12:
                    qvals.append(Cd_conn[a, b])
        Q_L = float(np.mean(qvals)) if qvals else 0.0

    # Rung-averaged charge density n(x)
    n_rung = []
    for x in range(Lx):
        vals = [float(n_tot[M.lat.lat2mps_idx((x, y, 0))]) for y in range(Ly)]
        n_rung.append(float(np.mean(vals)))

    # Spin structure factor S(qx, qy) at key momenta (pi, pi), (pi*(1-1/4), pi), (pi*(1-1/8), pi)
    coords = np.array([M.lat.mps2lat_idx(i)[:2] for i in range(N)], dtype=np.float64)
    def sf(mat, qx, qy):
        ph = np.exp(1j * (coords[:, 0] * qx + coords[:, 1] * qy))
        return float(np.real(np.vdot(ph, mat @ ph)) / N)

    spin_sf = {
        "pi_pi": sf(SzSz, math.pi, math.pi),
        "3pi4_pi": sf(SzSz, 0.75 * math.pi, math.pi),
        "7pi8_pi": sf(SzSz, 0.875 * math.pi, math.pi),
        "pi_3pi4": sf(SzSz, math.pi, 0.75 * math.pi),
    }

    return {
        "P_L": P_L, "P_L_conn": P_L_conn, "Q_L": Q_L,
        "Cd_00": float(Cd[0, 0]), "Cd_01": float(Cd[0, 1]) if n_val > 1 else 0.0,
        "Cd_conn_00": float(Cd_conn[0, 0]), "Cd_conn_01": float(Cd_conn[0, 1]) if n_val > 1 else 0.0,
        "max_abs_Cd_conn": float(np.max(np.abs(Cd_conn))),
        "Cd_by_dx": Cd_by_dx, "Cd_by_r": Cd_by_r,
        "n_rung": n_rung, "spin_sf": spin_sf,
        "meas_time_s": time.time() - t_meas,
    }


def save_json_atomic(path, obj):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=2)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Lx", type=int, required=True)
    ap.add_argument("--Ly", type=int, required=True)
    ap.add_argument("--bc_x", choices=["open", "periodic"], default="open")
    ap.add_argument("--bc_y", choices=["open", "periodic"], default="periodic")
    ap.add_argument("--U", type=float, default=8.0)
    ap.add_argument("--t", type=float, default=1.0)
    ap.add_argument("--tp", type=float, default=-0.2)
    ap.add_argument("--nup", type=int, required=True)
    ap.add_argument("--ndn", type=int, required=True)
    ap.add_argument("--chis", type=str, default="200,500,1000")
    ap.add_argument("--max_sweeps", type=int, default=16)
    ap.add_argument("--ref_x", type=str, default="")
    ap.add_argument("--init", type=str, default="neel_uniform", choices=["neel_uniform", "stripe4"])
    ap.add_argument("--out", type=str, required=True)
    ap.add_argument("--save_mps", type=str, default="")
    ap.add_argument("--resume_mps", type=str, default="")
    args = ap.parse_args()

    t_start = time.time()
    chis = [int(c.strip()) for c in args.chis.split(",") if c.strip()]
    ref_x_list = [int(x.strip()) for x in args.ref_x.split(",") if x.strip()] if args.ref_x.strip() else None

    model_params = {
        "cons_N": "N",
        "cons_Sz": "Sz",
        "t": args.t,
        "tp": args.tp,
        "U": args.U,
        "mu": 0.0,
        "V": 0.0,
        "lattice": "Square",
        "Lx": args.Lx,
        "Ly": args.Ly,
        "bc_MPS": "finite",
        "bc_x": args.bc_x,
        "bc_y": args.bc_y,
        "order": "default",
    }
    M = TTPrimeHubbardModel(model_params)

    if args.resume_mps and os.path.exists(args.resume_mps):
        import pickle
        with open(args.resume_mps, "rb") as f:
            psi = pickle.load(f)
        print(f"Resumed MPS from {args.resume_mps}", flush=True)
    else:
        init_states = make_initial_product_state(args.Lx, args.Ly, args.nup, args.ndn, init_mode=args.init)
        psi = MPS.from_product_state(M.lat.mps_sites(), init_states, bc=M.lat.bc_MPS)

    records = []
    # Preserve prior records if resuming into an existing output file
    if args.resume_mps and os.path.exists(args.out):
        try:
            with open(args.out) as f:
                prev = json.load(f)
            if isinstance(prev.get("records"), list):
                records = prev["records"]
        except Exception:
            pass

    params_dict = {
        "Lx": args.Lx,
        "Ly": args.Ly,
        "bc_x": args.bc_x,
        "bc_y": args.bc_y,
        "U": args.U,
        "t": args.t,
        "tp": args.tp,
        "nup": args.nup,
        "ndn": args.ndn,
        "chis": args.chis,
        "max_sweeps": args.max_sweeps,
        "ref_x": args.ref_x,
        "init": args.init,
        "out": args.out,
    }

    for chi in chis:
        t_chi = time.time()
        dmrg_params = {
            "mixer": True,
            "mixer_params": {
                "amplitude": 1.0e-4,
                "decay": 1.5,
                "disable_after": max(4, args.max_sweeps // 2),
            },
            "trunc_params": {
                "chi_max": chi,
                "svd_min": 1.0e-10,
            },
            "max_sweeps": args.max_sweeps,
            "min_sweeps": 4,
            "max_E_err": 1.0e-6,
            "max_S_err": 1.0e-4,
            "max_trunc_err": None,
            "norm_tol": 1.0e-3,
        }
        eng = dmrg.TwoSiteDMRGEngine(psi, M, dmrg_params)
        E0, psi = eng.run()
        t_dmrg = time.time() - t_chi
        max_trunc = float(max(eng.sweep_stats.get("max_trunc_err", [0.0])))

        obs = measure_observables(psi, M, args.Lx, args.Ly, args.bc_x, args.bc_y, ref_x_list=ref_x_list)
        peak_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        total_time = time.time() - t_start

        rec = {
            "chi": chi,
            "E0": float(E0),
            "E_per_site": float(E0) / (args.Lx * args.Ly),
            "max_trunc_err": max_trunc,
            "dmrg_time_s": t_dmrg,
            "total_time_s": total_time,
            "peak_rss_mb": peak_rss_mb,
        }
        rec.update(obs)
        # Replace existing record for same chi if present, else append
        records = [r for r in records if r.get("chi") != chi]
        records.append(rec)
        records.sort(key=lambda r: r["chi"])

        # Incremental atomic save after EVERY chi!
        save_json_atomic(args.out, {"params": params_dict, "records": records})

        if args.save_mps:
            import pickle
            os.makedirs(os.path.dirname(os.path.abspath(args.save_mps)), exist_ok=True)
            mps_path = f"{args.save_mps}_chi{chi}.pkl"
            with open(mps_path, "wb") as f:
                pickle.dump(psi, f)

        print(
            f"chi={chi} E0={E0:.8f} E/N={rec['E_per_site']:.8f} trunc={max_trunc:.2e} "
            f"P_L={rec['P_L']:.6e} Q_L={rec['Q_L']} rss={peak_rss_mb:.0f}MB t={total_time:.1f}s",
            flush=True,
        )


if __name__ == "__main__":
    main()
