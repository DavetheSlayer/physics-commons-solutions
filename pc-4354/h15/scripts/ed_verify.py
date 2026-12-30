#!/usr/bin/env python3
"""
Independent Exact Diagonalization (Lanczos) verifier for the 2D t-t' Hubbard model
and the PC-4354 standardized site-centered singlet d-wave pair operator Delta_x.

Hamiltonian:
  H = -t sum_{<i,j>,s} (c^dag_{i,s} c_{j,s} + h.c.)
      -t' sum_{<<i,j>>,s} (c^dag_{i,s} c_{j,s} + h.c.)
      + U sum_i n_{i,up} n_{i,dn}
Standard cuprate hole-doped convention: t = 1.0, t' = -0.2 (so -t' = +0.2 on diagonals), U = 8.0.

Pair operator (PC-4354 hubbard-2d convention):
  Delta_x = (4*sqrt(2))^{-1} sum_{e in {+x,-x,+y,-y}} eta_e (c_{x,up} c_{x+e,dn} - c_{x,dn} c_{x+e,up})
  with eta_{+/-x} = +1, eta_{+/-y} = -1.
  C_d(x, y) = <Delta_x^dag Delta_y>
  C_d^{conn}(x, y) = C_d(x, y) - C_d^{Wick}(x, y)
"""
import argparse, json, math, time
from itertools import combinations
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def build_lattice(Lx, Ly, bc_x, bc_y):
    def idx(x, y):
        return x * Ly + y
    nn_bonds = []
    nnn_bonds = []
    for x in range(Lx):
        for y in range(Ly):
            i = idx(x, y)
            # +x
            if x + 1 < Lx:
                nn_bonds.append((i, idx(x + 1, y)))
            elif bc_x == "periodic" and Lx > 2:
                nn_bonds.append((i, idx(0, y)))
            # +y
            if y + 1 < Ly:
                nn_bonds.append((i, idx(x, y + 1)))
            elif bc_y == "periodic" and Ly > 2:
                nn_bonds.append((i, idx(x, 0)))
            # +(1,1)
            if (x + 1 < Lx or (bc_x == "periodic" and Lx > 2)) and (y + 1 < Ly or (bc_y == "periodic" and Ly > 2)):
                nnn_bonds.append((i, idx((x + 1) % Lx, (y + 1) % Ly)))
            # +(1,-1)
            if (x + 1 < Lx or (bc_x == "periodic" and Lx > 2)) and (y - 1 >= 0 or (bc_y == "periodic" and Ly > 2)):
                nnn_bonds.append((i, idx((x + 1) % Lx, (y - 1) % Ly)))
    return nn_bonds, nnn_bonds

def build_spin_hop_matrix(Nsite, n_part, bonds, coeff):
    basis = [sum(1 << s for s in comb) for comb in combinations(range(Nsite), n_part)]
    idx_map = {b: k for k, b in enumerate(basis)}
    dim = len(basis)
    rows, cols, vals = [], [], []
    for col, state in enumerate(basis):
        for (i, j) in bonds:
            for (src, dst) in ((i, j), (j, i)):
                if ((state >> src) & 1) and not ((state >> dst) & 1):
                    # Fermionic sign: number of occupied bits strictly between src and dst
                    lo, hi = (src, dst) if src < dst else (dst, src)
                    mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
                    sign = -1.0 if (bin(state & mask).count("1") % 2) else 1.0
                    new_state = state ^ (1 << src) ^ (1 << dst)
                    rows.append(idx_map[new_state])
                    cols.append(col)
                    vals.append(coeff * sign)
    return basis, idx_map, sp.csc_matrix((vals, (rows, cols)), shape=(dim, dim))

def solve_ed(Lx, Ly, bc_x, bc_y, U, t, tp, nup, ndn):
    t0 = time.time()
    N = Lx * Ly
    nn_bonds, nnn_bonds = build_lattice(Lx, Ly, bc_x, bc_y)
    b_up, map_up, H1_nn_up = build_spin_hop_matrix(N, nup, nn_bonds, -t)
    _, _, H1_nnn_up = build_spin_hop_matrix(N, nup, nnn_bonds, -tp)
    H1_up = H1_nn_up + H1_nnn_up

    b_dn, map_dn, H1_nn_dn = build_spin_hop_matrix(N, ndn, nn_bonds, -t)
    _, _, H1_nnn_dn = build_spin_hop_matrix(N, ndn, nnn_bonds, -tp)
    H1_dn = H1_nn_dn + H1_nnn_dn

    dim_up, dim_dn = len(b_up), len(b_dn)
    dim = dim_up * dim_dn

    # Diagonal U term: U * popcount(s_up & s_dn)
    b_up_arr = np.array(b_up, dtype=np.uint32)
    b_dn_arr = np.array(b_dn, dtype=np.uint32)
    diag_U = np.empty((dim_up, dim_dn), dtype=np.float64)
    for iu in range(dim_up):
        ov = b_up_arr[iu] & b_dn_arr
        # fast popcount via bit_count or lookup
        diag_U[iu, :] = [int(x).bit_count() * U for x in ov]
    diag_U_flat = diag_U.ravel()

    def matvec(v):
        M = v.reshape((dim_up, dim_dn))
        out = H1_up @ M + M @ H1_dn.T
        out = out.ravel() + diag_U_flat * v
        return out

    linop = spla.LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
    evals, evecs = spla.eigsh(linop, k=1, which="SA", tol=1e-12)
    E0 = float(evals[0])
    psi = evecs[:, 0].reshape((dim_up, dim_dn))

    # Measure G_up[a,b] = <c^dag_{a,up} c_{b,up}> and G_dn[a,b]
    def green_spin(psi_mat, basis, idx_map, is_up):
        G = np.zeros((N, N), dtype=np.float64)
        for a in range(N):
            for b in range(N):
                if a == b:
                    occ = np.array([(s >> a) & 1 for s in basis], dtype=np.float64)
                    if is_up:
                        G[a, a] = float(np.sum((psi_mat ** 2) * occ[:, None]))
                    else:
                        G[a, a] = float(np.sum((psi_mat ** 2) * occ[None, :]))
                else:
                    rows, cols, vals = [], [], []
                    lo, hi = (a, b) if a < b else (b, a)
                    mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
                    for col, s in enumerate(basis):
                        if ((s >> b) & 1) and not ((s >> a) & 1):
                            sgn = -1.0 if (bin(s & mask).count("1") % 2) else 1.0
                            rows.append(idx_map[s ^ (1 << b) ^ (1 << a)])
                            cols.append(col)
                            vals.append(sgn)
                    op = sp.csc_matrix((vals, (rows, cols)), shape=(len(basis), len(basis)))
                    if is_up:
                        G[a, b] = float(np.sum(psi_mat * (op @ psi_mat)))
                    else:
                        G[a, b] = float(np.sum(psi_mat * (psi_mat @ op.T)))
        return G

    G_up = green_spin(psi, b_up, map_up, True)
    G_dn = green_spin(psi, b_dn, map_dn, False)

    # Apply Delta_{(i,j)} |psi> = (1/sqrt(2)) (c_{i,up} c_{j,dn} - c_{i,dn} c_{j,up}) |psi>
    # Note: we use spin-ordered convention: |s_up> (x) |s_dn>, where all up operators sit to the left of all dn operators.
    # For c_{i,up} c_{j,dn} |s_up, s_dn>:
    #   c_{j,dn} must pass through ALL nup up-electrons -> phase (-1)^{nup}, then pass through dn bits < j -> (-1)^{popcount(s_dn & ((1<<j)-1))}.
    #   c_{i,up} passes through up bits < i -> (-1)^{popcount(s_up & ((1<<i)-1))}.
    #   The global (-1)^{nup} is identical for both terms and cancels in <Delta^dag Delta>!
    b_up_m1 = [sum(1 << s for s in comb) for comb in combinations(range(N), nup - 1)]
    map_up_m1 = {b: k for k, b in enumerate(b_up_m1)}
    b_dn_m1 = [sum(1 << s for s in comb) for comb in combinations(range(N), ndn - 1)]
    map_dn_m1 = {b: k for k, b in enumerate(b_dn_m1)}

    def ann_op(basis_in, map_out, site):
        rows, cols, vals = [], [], []
        mask = (1 << site) - 1
        for col, s in enumerate(basis_in):
            if (s >> site) & 1:
                sgn = -1.0 if (bin(s & mask).count("1") % 2) else 1.0
                rows.append(map_out[s ^ (1 << site)])
                cols.append(col)
                vals.append(sgn)
        return sp.csc_matrix((vals, (rows, cols)), shape=(len(map_out), len(basis_in)))

    c_up = [ann_op(b_up, map_up_m1, i) for i in range(N)]
    c_dn = [ann_op(b_dn, map_dn_m1, i) for i in range(N)]

    def bond_pair_vec(i, j):
        # (c_{i,up} c_{j,dn} - c_{i,dn} c_{j,up}) / sqrt(2) applied to psi
        # Note: in our ordering c_{i,up} c_{j,dn} = (-1)^nup (c_up[i] x c_dn[j]), and
        # c_{i,dn} c_{j,up} = - c_{j,up} c_{i,dn} = -(-1)^nup (c_up[j] x c_dn[i]).
        # So (c_{i,up} c_{j,dn} - c_{i,dn} c_{j,up}) = (-1)^nup (c_up[i] x c_dn[j] + c_up[j] x c_dn[i])!
        # WAIT: Check! c_{i,up} c_{j,dn} - c_{i,dn} c_{j,up}:
        # Since {c_{i,dn}, c_{j,up}} = 0, - c_{i,dn} c_{j,up} = + c_{j,up} c_{i,dn}.
        # YES! Both terms have the SAME sign when all up operators are placed left of all dn operators!
        M1 = c_up[i] @ psi @ c_dn[j].T
        M2 = c_up[j] @ psi @ c_dn[i].T
        return (M1 + M2) / math.sqrt(2.0)

    # Interior sites (all 4 neighbors present)
    valid_sites = []
    site_vecs = {}
    site_bonds = {}
    for x in range(Lx):
        for y in range(Ly):
            if bc_x == "open" and (x == 0 or x == Lx - 1):
                continue
            if bc_y == "open" and (y == 0 or y == Ly - 1):
                continue
            i = x * Ly + y
            nbrs = [
                (((x + 1) % Lx) * Ly + y, +1.0),
                (((x - 1) % Lx) * Ly + y, +1.0),
                (x * Ly + ((y + 1) % Ly), -1.0),
                (x * Ly + ((y - 1) % Ly), -1.0),
            ]
            vec = np.zeros((len(b_up_m1), len(b_dn_m1)), dtype=np.float64)
            for nb, eta in nbrs:
                vec += (eta / 4.0) * bond_pair_vec(i, nb)
            valid_sites.append((x, y, i))
            site_vecs[i] = vec.ravel()
            site_bonds[i] = nbrs

    M_vs = len(valid_sites)
    Cd = np.zeros((M_vs, M_vs), dtype=np.float64)
    Cd_wick = np.zeros((M_vs, M_vs), dtype=np.float64)
    for a, (xa, ya, ia) in enumerate(valid_sites):
        for b, (xb, yb, ib) in enumerate(valid_sites):
            Cd[a, b] = float(np.dot(site_vecs[ia], site_vecs[ib]))
            w = 0.0
            for j1, eta1 in site_bonds[ia]:
                for j2, eta2 in site_bonds[ib]:
                    wb = 0.5 * (
                        G_up[ia, ib] * G_dn[j1, j2]
                        + G_up[ia, j2] * G_dn[j1, ib]
                        + G_up[j1, ib] * G_dn[ia, j2]
                        + G_up[j1, j2] * G_dn[ia, ib]
                    )
                    w += (eta1 * eta2 / 16.0) * wb
            Cd_wick[a, b] = w

    Cd_conn = Cd - Cd_wick
    P_L = float(np.sum(Cd) / (M_vs ** 2))
    P_L_conn = float(np.sum(Cd_conn) / (M_vs ** 2))

    # Q_L on torus: average of Cd_conn over separations >= Lmin / (2*sqrt(2))
    Q_L = None
    if bc_x == "periodic" and bc_y == "periodic":
        r_cut = min(Lx, Ly) / (2.0 * math.sqrt(2.0))
        vals = []
        for a, (xa, ya, _) in enumerate(valid_sites):
            for b, (xb, yb, _) in enumerate(valid_sites):
                dx = min(abs(xa - xb), Lx - abs(xa - xb))
                dy = min(abs(ya - yb), Ly - abs(ya - yb))
                if math.hypot(dx, dy) >= r_cut - 1e-12:
                    vals.append(Cd_conn[a, b])
        Q_L = float(np.mean(vals)) if vals else 0.0

    return {
        "Lx": Lx, "Ly": Ly, "bc_x": bc_x, "bc_y": bc_y,
        "U": U, "t": t, "tp": tp, "nup": nup, "ndn": ndn,
        "dim": dim, "E0": E0, "E_per_site": E0 / N,
        "P_L": P_L, "P_L_conn": P_L_conn, "Q_L": Q_L,
        "max_abs_Cd_conn": float(np.max(np.abs(Cd_conn))),
        "Cd_00": float(Cd[0, 0]), "Cd_01": float(Cd[0, 1]) if M_vs > 1 else 0.0,
        "Cd_conn_00": float(Cd_conn[0, 0]), "Cd_conn_01": float(Cd_conn[0, 1]) if M_vs > 1 else 0.0,
        "n_sites": [float(G_up[i, i] + G_dn[i, i]) for i in range(N)],
        "elapsed_s": time.time() - t0,
    }

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--Lx", type=int, required=True)
    ap.add_argument("--Ly", type=int, required=True)
    ap.add_argument("--bc_x", choices=["open", "periodic"], default="periodic")
    ap.add_argument("--bc_y", choices=["open", "periodic"], default="periodic")
    ap.add_argument("--U", type=float, default=8.0)
    ap.add_argument("--t", type=float, default=1.0)
    ap.add_argument("--tp", type=float, default=-0.2)
    ap.add_argument("--nup", type=int, required=True)
    ap.add_argument("--ndn", type=int, required=True)
    args = ap.parse_args()
    res = solve_ed(args.Lx, args.Ly, args.bc_x, args.bc_y, args.U, args.t, args.tp, args.nup, args.ndn)
    print(json.dumps(res, indent=2))
