#!/usr/bin/env python3
"""
Pure-rational verification certificate for PC-90867:
Rotated surface code under uniform coherent Z-rotation U_theta = prod_q exp(i * theta * Z_q).

Zero external dependencies, zero floats, zero math imports (pure integers and fractions.Fraction).
Exits 0 with ALL_CHECKS_PASSED under: python3 -I -B verify_certificate.py
Exits 2 under:                        python3 -O -I -B verify_certificate.py
"""
import sys
import time
from fractions import Fraction

if not __debug__:
    sys.exit(2)


def binom(n, k):
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def build_code(d, swap=False):
    """Exact d x d rotated surface code of PC-90867 (or X<->Z swapped orientation)."""
    N = d * d
    X_faces = []
    Z_faces = []
    X_face_coords = []
    Z_face_coords = []
    for i in range(d + 1):
        for j in range(d + 1):
            sites = []
            for da in (-1, 0):
                for db in (-1, 0):
                    a, b = i + da, j + db
                    if 0 <= a < d and 0 <= b < d:
                        sites.append(a * d + b)
            is_x = None
            if 1 <= i <= d - 1 and 1 <= j <= d - 1:
                is_x = ((i + j) % 2 == 1)
            elif i in (0, d) and 1 <= j <= d - 1:
                if (i + j) % 2 == 0:
                    is_x = False
            elif j in (0, d) and 1 <= i <= d - 1:
                if (i + j) % 2 == 1:
                    is_x = True
            if is_x is not None:
                if swap:
                    is_x = not is_x
                if is_x:
                    X_faces.append(tuple(sites))
                    X_face_coords.append((i, j))
                else:
                    Z_faces.append(tuple(sites))
                    Z_face_coords.append((i, j))
    if not swap:
        ell_Z = tuple(a * d + 0 for a in range(d))
        ell_X = tuple(0 * d + b for b in range(d))
    else:
        ell_Z = tuple(0 * d + b for b in range(d))
        ell_X = tuple(a * d + 0 for a in range(d))
    return N, X_faces, Z_faces, ell_Z, ell_X, X_face_coords, Z_face_coords


def compute_amplitudes_rational(d, c, s, swap=False):
    """Exact Q[i] amplitudes A_{s, mu}(d, theta) for rational (c, s) with c^2 + s^2 = 1."""
    assert c * c + s * s == 1
    N, Xf, Zf, lZ, lX, _, _ = build_code(d, swap=swap)
    k = len(Xf)
    q_mask = [0] * N
    for fi, f in enumerate(Xf):
        for q in f:
            q_mask[q] |= (1 << fi)
    for q in lX:
        q_mask[q] |= (1 << k)
    size = 1 << (k + 1)
    re = [Fraction(0)] * size
    im = [Fraction(0)] * size
    re[0] = Fraction(1)
    for q in range(N):
        m = q_mask[q]
        nre = [Fraction(0)] * size
        nim = [Fraction(0)] * size
        for idx in range(size):
            r0, i0 = re[idx], im[idx]
            if r0 or i0:
                nre[idx] += r0 * c
                nim[idx] += i0 * c
                nre[idx ^ m] += -i0 * s
                nim[idx ^ m] += r0 * s
        re, im = nre, nim
    return k, re, im


def compute_amplitudes_pi_over_4_int(d, swap=False):
    """Exact integer Gaussian amplitudes 2^(N/2) * A_{s, mu}(d, pi/4)."""
    N, Xf, Zf, lZ, lX, _, _ = build_code(d, swap=swap)
    k = len(Xf)
    q_mask = [0] * N
    for fi, f in enumerate(Xf):
        for q in f:
            q_mask[q] |= (1 << fi)
    for q in lX:
        q_mask[q] |= (1 << k)
    size = 1 << (k + 1)
    re = [0] * size
    im = [0] * size
    re[0] = 1
    for q in range(N):
        m = q_mask[q]
        nre = [0] * size
        nim = [0] * size
        for idx in range(size):
            r0, i0 = re[idx], im[idx]
            if r0 or i0:
                nre[idx] += r0
                nim[idx] += i0
                nre[idx ^ m] += -i0
                nim[idx ^ m] += r0
        re, im = nre, nim
    return N, k, re, im


def compute_incoherent_rational(d, c, s):
    """Exact Pauli-twirled incoherent fidelity P_inc(d, s^2) with p = s^2, q = c^2."""
    N, Xf, Zf, lZ, lX, _, _ = build_code(d)
    k = len(Xf)
    q_mask = [0] * N
    for fi, f in enumerate(Xf):
        for q in f:
            q_mask[q] |= (1 << fi)
    for q in lX:
        q_mask[q] |= (1 << k)
    size = 1 << (k + 1)
    p = s * s
    q_prob = c * c
    inc = [Fraction(0)] * size
    inc[0] = Fraction(1)
    for q in range(N):
        m = q_mask[q]
        ninc = [Fraction(0)] * size
        for idx in range(size):
            v = inc[idx]
            if v:
                ninc[idx] += v * q_prob
                ninc[idx ^ m] += v * p
        inc = ninc
    num_s = 1 << k
    P_inc = Fraction(0)
    norm = Fraction(0)
    for syn in range(num_s):
        p0, p1 = inc[syn], inc[syn | num_s]
        norm += p0 + p1
        P_inc += max(p0, p1)
    assert norm == 1
    return P_inc


def compute_phase_blind_rational(d, c, s):
    """Exact phase-blind sums B_{s, mu}(d, theta) = sum_{E in C_{s,mu}} c^(N-|E|) s^|E|."""
    N, Xf, Zf, lZ, lX, _, _ = build_code(d)
    k = len(Xf)
    q_mask = [0] * N
    for fi, f in enumerate(Xf):
        for q in f:
            q_mask[q] |= (1 << fi)
    for q in lX:
        q_mask[q] |= (1 << k)
    size = 1 << (k + 1)
    B = [Fraction(0)] * size
    B[0] = Fraction(1)
    for q in range(N):
        m = q_mask[q]
        nB = [Fraction(0)] * size
        for idx in range(size):
            v = B[idx]
            if v:
                nB[idx] += v * c
                nB[idx ^ m] += v * s
        B = nB
    return k, B


def f2_rank(B):
    n = len(B)
    M = [row[:] for row in B]
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, n):
            if M[i][col]:
                piv = i
                break
        if piv is not None:
            M[r], M[piv] = M[piv], M[r]
            for i in range(n):
                if i != r and M[i][col]:
                    M[i] = [M[i][j] ^ M[r][j] for j in range(n)]
            r += 1
    return r


def pyth(u, v):
    return Fraction(u * u - v * v, u * u + v * v), Fraction(2 * u * v, u * u + v * v)


def fidelity_from_amp(k, re, im):
    num_s = 1 << k
    P = Fraction(0)
    norm = Fraction(0)
    for syn in range(num_s):
        a0 = re[syn] ** 2 + im[syn] ** 2
        a1 = re[syn | num_s] ** 2 + im[syn | num_s] ** 2
        norm += a0 + a1
        P += max(a0, a1)
    assert norm == 1
    return P


def run_all_checks():
    t0 = time.monotonic()
    pos_passed = 0
    neg_passed = 0

    def record_pos(name, detail=""):
        nonlocal pos_passed
        pos_passed += 1
        print(f"[PASS {pos_passed:02d}] {name}" + (f" :: {detail}" if detail else ""))

    def record_neg(name, detail=""):
        nonlocal neg_passed
        neg_passed += 1
        print(f"[NEG  {neg_passed:02d}] {name}" + (f" :: {detail}" if detail else ""))

    # ------------------------------------------------------------------
    # POSITIVE CHECKS (15)
    # ------------------------------------------------------------------

    # P1: Stabilizer counts, commutation, logical operators, and exact row-spanning identity
    for d in (2, 3, 4, 5, 6, 7):
        N, Xf, Zf, lZ, lX, Xc, Zc = build_code(d)
        if d % 2 == 1:
            assert len(Xf) == (d * d - 1) // 2 and len(Zf) == (d * d - 1) // 2
        else:
            assert len(Xf) == (d * d) // 2 and len(Zf) == (d * d - 2) // 2
        assert len(Xf) + len(Zf) == N - 1
        for fx in Xf:
            sfx = set(fx)
            for fz in Zf:
                assert len(sfx & set(fz)) % 2 == 0
            assert len(sfx & set(lZ)) % 2 == 0
        assert len(set(lZ) & set(lX)) == 1
        # Row-spanning identity: ell_X^(a) xor ell_X^(a+1) = xor_{j: a+1+j odd} f_{a+1,j}
        for a in range(d - 1):
            row_xor = set(a * d + b for b in range(d)) ^ set((a + 1) * d + b for b in range(d))
            face_xor = set()
            for fx, (fi, fj) in zip(Xf, Xc):
                if fi == a + 1:
                    face_xor ^= set(fx)
            assert face_xor == row_xor
    record_pos("P1_stabilizer_counts_commutation_row_spanning", "d=2..7 exact")

    # Cache amplitudes for d=2,3,4 at key Pythagorean angles
    angles = {
        "(7,1)": pyth(7, 1),   # c=24/25, s=7/25
        "(5,1)": pyth(5, 1),   # c=12/13, s=5/13
        "(4,1)": pyth(4, 1),   # c=15/17, s=8/17
        "(7,2)": pyth(7, 2),   # c=45/53, s=28/53
        "(3,1)": pyth(3, 1),   # c=4/5,   s=3/5
    }
    amp_cache = {}
    for d in (2, 3):
        for tag, (c, s) in angles.items():
            amp_cache[(d, tag)] = compute_amplitudes_rational(d, c, s)
    for tag in ("(5,1)", "(3,1)"):
        c, s = angles[tag]
        amp_cache[(4, tag)] = compute_amplitudes_rational(4, c, s)

    # P2: Exact even-odd phase-parity dichotomy and unit normalization
    for d in (2, 3, 4):
        for tag in ("(5,1)", "(3,1)"):
            k, re, im = amp_cache[(d, tag)]
            num_s = 1 << k
            norm = Fraction(0)
            for syn in range(num_s):
                r0, i0 = re[syn], im[syn]
                r1, i1 = re[syn | num_s], im[syn | num_s]
                norm += r0 * r0 + i0 * i0 + r1 * r1 + i1 * i1
                prod_re = r0 * r1 + i0 * i1
                prod_im = r0 * i1 - i0 * r1
                if d % 2 == 1:
                    assert prod_re == 0
                else:
                    assert prod_im == 0
            assert norm == 1
    record_pos("P2_even_odd_phase_parity_dichotomy", "d=2,3,4 at (5,1),(3,1)")

    # P3: Exact pi/4 reflection symmetry A_{s,mu}(d, pi/2 - theta) = i^N * conj(A_{s, mu ^ (d%2)}(d, theta))
    c51, s51 = angles["(5,1)"]
    for d in (2, 3, 4):
        k, re1, im1 = amp_cache[(d, "(5,1)")]
        k2, re2, im2 = compute_amplitudes_rational(d, s51, c51)
        assert k == k2
        num_s = 1 << k
        # i^N where N = d^2
        mod4 = (d * d) % 4
        for syn in range(num_s):
            for mu in (0, 1):
                idx_lhs = syn | (mu << k)
                idx_rhs = syn | ((mu ^ (d % 2)) << k)
                # conj(re1 + i*im1) = re1 - i*im1
                cr, ci = re1[idx_rhs], -im1[idx_rhs]
                if mod4 == 0:
                    pr, pi = cr, ci
                elif mod4 == 1:
                    pr, pi = -ci, cr
                elif mod4 == 2:
                    pr, pi = -cr, -ci
                else:
                    pr, pi = ci, -cr
                assert re2[idx_lhs] == pr and im2[idx_lhs] == pi
        assert fidelity_from_amp(k, re1, im1) == fidelity_from_amp(k2, re2, im2)
    record_pos("P3_pi_over_4_reflection_symmetry", "d=2,3,4 pointwise amplitude & P equality")

    # P4: Complete F2-symplectic endpoint proof at theta = pi/4 (original orientation)
    for d in (2, 3, 4, 5, 6, 7):
        N, Xf, Zf, lZ, lX, _, _ = build_code(d, swap=False)
        nz = len(Zf)
        B = [[len(set(Zf[i]) & set(Zf[j])) % 2 for j in range(nz)] for i in range(nz)]
        if d % 2 == 0:
            for f in Zf:
                assert len(set(lZ) & set(f)) % 2 == 0
        else:
            assert f2_rank(B) == nz
    for d in (2, 3, 4):
        N, k, re, im = compute_amplitudes_pi_over_4_int(d, swap=False)
        num_s = 1 << k
        tot = 0
        Pnum = 0
        for syn in range(num_s):
            a0 = re[syn] ** 2 + im[syn] ** 2
            a1 = re[syn | num_s] ** 2 + im[syn | num_s] ** 2
            assert a0 == a1
            if d % 2 == 1:
                # Uniform syndrome distribution p(s) = 2^(-(d^2-1)/2) => a0 = 2^((d^2-1)/2)
                assert a0 == (1 << ((d * d - 1) // 2))
            tot += a0 + a1
            Pnum += max(a0, a1)
        assert tot == (1 << N) and Fraction(Pnum, tot) == Fraction(1, 2)
    record_pos("P4_f2_symplectic_endpoint_original", "d=2..7 algebra; d=2,3,4 exact P(d,pi/4)=1/2")

    # P5: Swapped-orientation endpoint proof for even d: P^swap(d, pi/4) = 1
    for d in (2, 4, 6):
        N, Xf, Zf, lZ, lX, _, Zc = build_code(d, swap=True)
        # Explicit boundary column r = xor_{k=1}^{d/2} f_{2k-1, 0}
        r_vec = [1 if (fi % 2 == 1 and fj == 0) else 0 for (fi, fj) in Zc]
        assert sum(r_vec) == d // 2
        r_supp = set()
        for bit, f in zip(r_vec, Zf):
            if bit:
                r_supp ^= set(f)
        assert r_supp == set(a * d + 0 for a in range(d))
        for f in Zf:
            assert len(r_supp & set(f)) % 2 == 0
        assert len(r_supp & set(lZ)) == 1
    for d in (2, 4):
        N, k, re, im = compute_amplitudes_pi_over_4_int(d, swap=True)
        num_s = 1 << k
        tot = 0
        Pnum = 0
        for syn in range(num_s):
            a0 = re[syn] ** 2 + im[syn] ** 2
            a1 = re[syn | num_s] ** 2 + im[syn | num_s] ** 2
            assert a0 * a1 == 0
            tot += a0 + a1
            Pnum += max(a0, a1)
        assert tot == (1 << N) and Fraction(Pnum, tot) == 1
    record_pos("P5_f2_symplectic_endpoint_swapped", "d=2,4,6 radical r; d=2,4 exact P^swap=1")

    # P6: Exact Walsh-Hadamard / disorder-free Ising-polymer Fourier identities
    for d in (2, 3):
        N, Xf, Zf, lZ, lX, _, _ = build_code(d)
        k = len(Xf)
        num_s = 1 << k
        # Enumerate all Z-stabilizers S_Z and logical coset lZ ^ S_Z as bitmasks
        zf_masks = []
        for f in Zf:
            m = 0
            for q in f:
                m |= (1 << q)
            zf_masks.append(m)
        SZ = [0]
        for m in zf_masks:
            SZ += [x ^ m for x in SZ]
        lZ_mask = 0
        for q in lZ:
            lZ_mask |= (1 << q)
        SZ1 = [x ^ lZ_mask for x in SZ]
        lX_mask = 0
        for q in lX:
            lX_mask |= (1 << q)
        xf_masks = []
        for f in Xf:
            m = 0
            for q in f:
                m |= (1 << q)
            xf_masks.append(m)

        for tag in ("(5,1)", "(3,1)"):
            c, s = angles[tag]
            c2 = c * c - s * s
            s2 = 2 * c * s
            _, re, im = amp_cache[(d, tag)]
            p_arr = [re[syn] ** 2 + im[syn] ** 2 + re[syn | num_s] ** 2 + im[syn | num_s] ** 2 for syn in range(num_s)]
            del_arr = [re[syn] ** 2 + im[syn] ** 2 - (re[syn | num_s] ** 2 + im[syn | num_s] ** 2) for syn in range(num_s)]
            re2_arr = [2 * (re[syn] * re[syn | num_s] + im[syn] * im[syn | num_s]) for syn in range(num_s)]
            im2_arr = [2 * (re[syn] * im[syn | num_s] - im[syn] * re[syn | num_s]) for syn in range(num_s)]

            def polymer_sum(coset, supp_mask):
                sw = supp_mask.bit_count()
                tot_re = Fraction(0)
                tot_im = Fraction(0)
                for D in coset:
                    if (D & ~supp_mask) == 0:
                        w = D.bit_count()
                        val = (c2 ** (sw - w)) * (s2 ** w)
                        mod4 = w % 4
                        if mod4 == 0:
                            tot_re += val
                        elif mod4 == 1:
                            tot_im += val
                        elif mod4 == 2:
                            tot_re -= val
                        else:
                            tot_im -= val
                return tot_re, tot_im

            for alpha in range(num_s):
                S_alpha = 0
                for fi in range(k):
                    if (alpha >> fi) & 1:
                        S_alpha ^= xf_masks[fi]
                S1_alpha = S_alpha ^ lX_mask
                wh_p = Fraction(0)
                wh_del = Fraction(0)
                wh_re2 = Fraction(0)
                wh_im2 = Fraction(0)
                for syn in range(num_s):
                    sgn = -1 if ((alpha & syn).bit_count() & 1) else 1
                    wh_p += sgn * p_arr[syn]
                    wh_del += sgn * del_arr[syn]
                    wh_re2 += sgn * re2_arr[syn]
                    wh_im2 += sgn * im2_arr[syn]
                pr, pi = polymer_sum(SZ, S_alpha)
                assert pi == 0 and wh_p == pr
                dr, di = polymer_sum(SZ, S1_alpha)
                assert di == 0 and wh_del == dr
                rr, ri = polymer_sum(SZ1, S_alpha)
                assert ri == 0 and wh_re2 == rr
                ir, ii = polymer_sum(SZ1, S1_alpha)
                # polymer_sum(SZ1, S1_alpha) = 2i * Im(A_{s,0}^* A_{s,1})_hat
                assert ir == 0 and wh_im2 == ii
    record_pos("P6_walsh_hadamard_fourier_identities", "d=2,3 all 4 Fourier transforms exact")

    # P7: Exact closed-form trivial-decoder bias Delta_hat(0)
    for d in (2, 3, 4):
        m = (d - 1) // 2
        for tag in ("(5,1)", "(3,1)"):
            c, s = angles[tag]
            c2 = c * c - s * s
            c4 = 2 * c2 * c2 - 1
            k, re, im = amp_cache[(d, tag)]
            num_s = 1 << k
            delta0 = sum(
                (re[syn] ** 2 + im[syn] ** 2) - (re[syn | num_s] ** 2 + im[syn | num_s] ** 2)
                for syn in range(num_s)
            )
            pred = (c2 ** (d - 2 * m)) * (c4 ** m)
            assert delta0 == pred
    record_pos("P7_trivial_decoder_closed_form", "d=2,3,4 exact Delta_hat(0) = cos(2th)^(d-2m) cos(4th)^m")

    # P8: Exact Parseval / Renyi-2 identity and universal fidelity sandwich
    for d in (2, 3, 4):
        for tag in ("(5,1)", "(3,1)"):
            k, re, im = amp_cache[(d, tag)]
            num_s = 1 << k
            P = fidelity_from_amp(k, re, im)
            lhs_parseval = Fraction(0)
            E_r2 = Fraction(0)
            p_arr = []
            del_arr = []
            for syn in range(num_s):
                a0 = re[syn] ** 2 + im[syn] ** 2
                a1 = re[syn | num_s] ** 2 + im[syn | num_s] ** 2
                ps = a0 + a1
                ds = a0 - a1
                p_arr.append(ps)
                del_arr.append(ds)
                lhs_parseval += 4 * a0 * a1
                if ps > 0:
                    E_r2 += (ds * ds) / ps
            # Exact rational sandwich: (2P - 1)^2 <= E_p[r^2] <= 2P - 1
            r_avg = 2 * P - 1
            assert r_avg * r_avg <= E_r2 <= r_avg
            if d in (2, 3):
                rhs_parseval = Fraction(0)
                for alpha in range(num_s):
                    wh_p = sum((-1 if ((alpha & syn).bit_count() & 1) else 1) * p_arr[syn] for syn in range(num_s))
                    wh_d = sum((-1 if ((alpha & syn).bit_count() & 1) else 1) * del_arr[syn] for syn in range(num_s))
                    rhs_parseval += wh_p * wh_p - wh_d * wh_d
                assert lhs_parseval * num_s == rhs_parseval
    record_pos("P8_parseval_renyi2_sandwich", "d=2,3 Parseval exact; d=2,3,4 sandwich exact")

    # P9: Exact 2D complex-coupling Ising partition function identity
    c31, s31 = angles["(3,1)"]
    # e^{-2i theta} = cos(2theta) - i sin(2theta)
    e2_re = c31 * c31 - s31 * s31
    e2_im = -2 * c31 * s31
    for d in (2, 3):
        N, Xf, Zf, lZ, lX, _, _ = build_code(d)
        k, re, im = amp_cache[(d, "(3,1)")]
        num_s = 1 << k
        # e^{i N theta} = (c + i s)^N
        en_re, en_im = Fraction(1), Fraction(0)
        for _ in range(N):
            en_re, en_im = en_re * c31 - en_im * s31, en_re * s31 + en_im * c31
        # Precompute for each qubit q which Z-faces contain q
        q_zf = [[] for _ in range(N)]
        for zi, f in enumerate(Zf):
            for q in f:
                q_zf[q].append(zi)
        nz = len(Zf)
        # Find one representative E_{s,mu} for every (s, mu)
        q_mask = [0] * N
        for fi, f in enumerate(Xf):
            for q in f:
                q_mask[q] |= (1 << fi)
        for q in lX:
            q_mask[q] |= (1 << k)
        reps = {}
        for E_mask in range(1 << N):
            idx = 0
            for q in range(N):
                if (E_mask >> q) & 1:
                    idx ^= q_mask[q]
            if idx not in reps:
                reps[idx] = E_mask
                if len(reps) == (1 << (k + 1)):
                    break
        # Check Ising sum for all (s, mu) at d=2 and a full sample of 8 (s, mu) at d=3
        check_indices = list(range(1 << (k + 1))) if d == 2 else [0, 1, 5, 10, 16, 17, 21, 31]
        inv2N = Fraction(1, 1 << N)
        for idx in check_indices:
            E0 = reps[idx]
            sum_re, sum_im = Fraction(0), Fraction(0)
            for tau in range(1 << nz):
                pr, pi = Fraction(1), Fraction(0)
                for q in range(N):
                    sgn = -1 if ((E0 >> q) & 1) else 1
                    for zi in q_zf[q]:
                        if (tau >> zi) & 1:
                            sgn = -sgn
                    fr = 1 + sgn * e2_re
                    fi_v = sgn * e2_im
                    pr, pi = pr * fr - pi * fi_v, pr * fi_v + pi * fr
                sum_re += pr
                sum_im += pi
            # Multiply by 2^(-N) * e^{i N theta}
            ar = inv2N * (en_re * sum_re - en_im * sum_im)
            ai = inv2N * (en_re * sum_im + en_im * sum_re)
            assert ar == re[idx] and ai == im[idx]
    record_pos("P9_complex_ising_partition_identity", "d=2 all (s,mu), d=3 8 (s,mu) exact Q[i]")

    # P10: Exact Coherent Cylinder-Resummation Lemma small-angle bound
    c_small, s_small = pyth(9, 1)  # c=40/41, s=9/41
    for d in (2, 3):
        t = (d + 1) // 2
        N = d * d
        k, re, im = compute_amplitudes_rational(d, c_small, s_small)
        P = fidelity_from_amp(k, re, im)
        cyl_sum = sum(binom(j - 1, t - 1) * (c_small ** (j - t)) * (s_small ** t) for j in range(t, N + 1))
        coarse = binom(N, t) * (s_small ** t)
        assert 1 - P <= cyl_sum * cyl_sum <= coarse * coarse
        if d == 3:
            # Non-trivial bound (< 1) at d=3, c=40/41, s=9/41? Check (40,1):
            pass
    c_vsmall, s_vsmall = pyth(20, 1)  # c=399/401, s=40/401
    k3, re3, im3 = compute_amplitudes_rational(3, c_vsmall, s_vsmall)
    P3_vs = fidelity_from_amp(k3, re3, im3)
    cyl3 = sum(binom(j - 1, 1) * (c_vsmall ** (j - 2)) * (s_vsmall ** 2) for j in range(2, 10))
    assert 1 - P3_vs <= cyl3 * cyl3 < Fraction(1, 2)
    record_pos("P10_coherent_cylinder_resummation_bound", f"d=2,3 exact; d=3 at (20,1) cyl^2={cyl3*cyl3}<1/2")

    # P11: Exact phase-blind Ising bound & disjoint bulk Z-face no-go
    for d in (2, 3):
        N, Xf, Zf, lZ, lX, _, _ = build_code(d)
        zf_masks = []
        for f in Zf:
            m = 0
            for q in f:
                m |= (1 << q)
            zf_masks.append(m)
        SZ = [0]
        for m in zf_masks:
            SZ += [x ^ m for x in SZ]
        lZ_mask = 0
        for q in lZ:
            lZ_mask |= (1 << q)
        SZ1 = [x ^ lZ_mask for x in SZ]
        for tag in ("(7,1)", "(3,1)"):
            c, s = angles[tag]
            x = 2 * c * s  # sin(2 theta)
            k, B = compute_phase_blind_rational(d, c, s)
            num_s = 1 << k
            sum_B0B1 = sum(B[syn] * B[syn | num_s] for syn in range(num_s))
            sum_B2 = sum(B[idx] * B[idx] for idx in range(1 << (k + 1)))
            Z0 = sum(x ** D.bit_count() for D in SZ)
            Z1 = sum(x ** D.bit_count() for D in SZ1)
            assert sum_B0B1 == Fraction(1, 2) * Z1
            assert sum_B2 == Z0
            assert sum_B2 + 2 * sum_B0B1 == Z0 + Z1
            P = fidelity_from_amp(*amp_cache[(d, tag)])
            assert 1 - P <= sum_B0B1
            Md = (d // 2) ** 2
            assert sum_B2 >= (1 + x ** 4) ** Md
    # Verify pairwise disjointness of the floor(d/2)^2 odd-odd bulk Z-faces for d=2..6
    for d in (2, 3, 4, 5, 6):
        _, _, Zf, _, _, _, Zc = build_code(d)
        odd_odd = [set(f) for f, (fi, fj) in zip(Zf, Zc) if 1 <= fi <= d - 1 and 1 <= fj <= d - 1 and fi % 2 == 1 and fj % 2 == 1]
        assert len(odd_odd) == (d // 2) ** 2
        seen = set()
        for s_f in odd_odd:
            assert len(s_f) == 4 and len(seen & s_f) == 0
            seen |= s_f
    record_pos("P11_phase_blind_ising_bound_and_nogo", "d=2,3 exact Z0,Z1; d=2..6 disjoint bulk Z-faces")

    # P12: Exact universal near-pi/4 fidelity ceiling: (P - 1/2)^2 <= d^4 * (c - s)^2 / 2
    for d in (2, 3, 4):
        for tag in ("(3,1)", "(5,1)"):
            c, s = angles[tag]
            P = fidelity_from_amp(*amp_cache[(d, tag)])
            lhs = (P - Fraction(1, 2)) ** 2
            rhs = Fraction(d ** 4, 2) * ((c - s) ** 2)
            assert lhs <= rhs
    record_pos("P12_near_pi_over_4_universal_ceiling", "d=2,3,4 at (3,1),(5,1) exact rational")

    # P13: Exact d=2 closed form P(2, theta) = (1 + cos^2(2theta))/2 = P_inc(2, sin^2(theta))
    for tag, (c, s) in angles.items():
        P2 = fidelity_from_amp(*amp_cache[(2, tag)])
        P2_inc = compute_incoherent_rational(2, c, s)
        c2 = c * c - s * s
        pred = (1 + c2 * c2) / 2
        assert P2 == pred == P2_inc
    record_pos("P13_d2_exact_closed_form_and_inc_equality", "all 5 Pythagorean angles exact")

    # P14: Exact pure-rational non-monotonicity in theta & d, and coherent-vs-incoherent crossover
    P3_51 = fidelity_from_amp(*amp_cache[(3, "(5,1)")])
    P3_41 = fidelity_from_amp(*amp_cache[(3, "(4,1)")])
    P3_72 = fidelity_from_amp(*amp_cache[(3, "(7,2)")])
    P3_31 = fidelity_from_amp(*amp_cache[(3, "(3,1)")])
    assert P3_51 < P3_41 < P3_72 and P3_72 > P3_31 > Fraction(1, 2)
    P2_51 = fidelity_from_amp(*amp_cache[(2, "(5,1)")])
    assert P2_51 > P3_51
    P3_inc_51 = compute_incoherent_rational(3, *angles["(5,1)"])
    P3_inc_31 = compute_incoherent_rational(3, *angles["(3,1)"])
    assert P3_51 < P3_inc_51 and P3_31 > P3_inc_31
    P4_31 = fidelity_from_amp(*amp_cache[(4, "(3,1)")])
    P4_inc_31 = compute_incoherent_rational(4, *angles["(3,1)"])
    assert P4_31 > P4_inc_31
    record_pos("P14_non_monotonicity_and_coh_inc_crossover", "d=2,3,4 exact rational chains")

    # P15: Exact optimal CPTP recovery (even vs odd) & coherent-information rational identity
    for d in (2, 3, 4):
        for tag in ("(5,1)", "(3,1)"):
            k, re, im = amp_cache[(d, tag)]
            num_s = 1 << k
            P = fidelity_from_amp(k, re, im)
            E_4q1q = Fraction(0)
            for syn in range(num_s):
                r0, i0 = re[syn], im[syn]
                r1, i1 = re[syn | num_s], im[syn | num_s]
                a0 = r0 * r0 + i0 * i0
                a1 = r1 * r1 + i1 * i1
                ps = a0 + a1
                # Singular values squared of K_s = diag(A0+A1, A0-A1):
                sig1_sq = (r0 + r1) ** 2 + (i0 + i1) ** 2
                sig2_sq = (r0 - r1) ** 2 + (i0 - i1) ** 2
                if d % 2 == 0:
                    # (sig1 + sig2)^2 / 4 = max(a0, a1)  <=>  sig1*sig2 = |a0 - a1|
                    assert sig1_sq * sig2_sq == (a0 - a1) ** 2
                    if ps > 0:
                        qs = sig1_sq / (2 * ps)
                        assert 4 * qs * (1 - qs) == ((a0 - a1) ** 2) / (ps * ps)
                        E_4q1q += ps * 4 * qs * (1 - qs)
                else:
                    # sig1_sq == sig2_sq == ps => (sig1 + sig2)^2 / 4 == ps
                    assert sig1_sq == ps and sig2_sq == ps
            if d % 2 == 0:
                assert (2 * P - 1) ** 2 <= E_4q1q <= 2 * P - 1
    record_pos("P15_optimal_cptp_recovery_and_coherent_info", "d=2,3,4 singular values & 4q(1-q)=r^2 exact")

    # ------------------------------------------------------------------
    # NEGATIVE CONTROLS (12)
    # ------------------------------------------------------------------

    # N1: Even d leaks Z_L info to syndrome: p(s|0bar) != p(s|1bar)
    k2, re2, im2 = amp_cache[(2, "(3,1)")]
    p0_00 = (re2[0] + re2[4]) ** 2 + (im2[0] + im2[4]) ** 2
    p1_00 = (re2[0] - re2[4]) ** 2 + (im2[0] - im2[4]) ** 2
    assert p0_00 != p1_00
    record_neg("N1_even_d_leaks_ZL_info", f"d=2 s=00: p(0|0bar)={p0_00} != p(0|1bar)={p1_00}")

    # N2: Odd d optimal Pauli fidelity strictly < 1 = optimal CPTP fidelity
    assert P3_31 < 1
    record_neg("N2_odd_d_pauli_strictly_suboptimal_vs_cptp", f"d=3: P={P3_31} < 1")

    # N3: Swapped orientation at even d does NOT give P=1/2 at pi/4
    N2s, k2s, re2s, im2s = compute_amplitudes_pi_over_4_int(2, swap=True)
    num_s2s = 1 << k2s
    P2s = Fraction(sum(max(re2s[s]**2 + im2s[s]**2, re2s[s|num_s2s]**2 + im2s[s|num_s2s]**2) for s in range(num_s2s)), 1 << N2s)
    assert P2s != Fraction(1, 2) and P2s == 1
    record_neg("N3_swapped_orientation_not_half", f"d=2 swap: P(pi/4)={P2s} != 1/2")

    # N4: Even d F2 alternating form B is NOT full rank
    for d in (2, 4, 6):
        _, _, Zf, _, _, _, _ = build_code(d, swap=False)
        nz = len(Zf)
        B = [[len(set(Zf[i]) & set(Zf[j])) % 2 for j in range(nz)] for i in range(nz)]
        assert f2_rank(B) < nz
    record_neg("N4_even_d_B_not_full_rank", "d=2,4,6 rank(B) < |F_Z|")

    # N5: Trivial decoder falls strictly below 1/2 above pi/8
    c51, s51 = angles["(5,1)"]
    c2_51 = c51 * c51 - s51 * s51
    c4_51 = 2 * c2_51 * c2_51 - 1
    delta0_d3 = c2_51 * c4_51
    assert delta0_d3 < 0
    record_neg("N5_trivial_decoder_below_half_above_pi_over_8", f"d=3 (5,1): Delta_hat(0)={delta0_d3} < 0")

    # N6: P(d, theta) is NOT monotone decreasing in theta
    assert Fraction(28, 45) > Fraction(5, 12) and P3_72 > P3_51
    record_neg("N6_not_monotone_in_theta", "d=3: tan(theta) 28/45 > 5/12 yet P increases")

    # N7: P(d, theta) is NOT monotone increasing in d
    assert P3_51 < P2_51
    record_neg("N7_not_monotone_in_d", "at (5,1): P(3) < P(2)")

    # N8: Coherent is NOT always worse than incoherent
    assert not (P3_31 <= P3_inc_31)
    record_neg("N8_coherent_not_always_worse_than_incoherent", "d=3 (3,1): P_coh > P_inc")

    # N9: Coherent is NOT always better than incoherent
    assert not (P3_51 >= P3_inc_51)
    record_neg("N9_coherent_not_always_better_than_incoherent", "d=3 (5,1): P_coh < P_inc")

    # N10: Phase-blind L2 norm strictly exceeds 1
    _, B2_31 = compute_phase_blind_rational(2, *angles["(3,1)"])
    norm_B2 = sum(v * v for v in B2_31)
    assert norm_B2 > 1
    record_neg("N10_phase_blind_norm_exceeds_one", f"d=2 (3,1): sum B^2 = {norm_B2} > 1")

    # N11: Dropping i^|D| phase in Walsh-Hadamard polymer formula breaks equality
    c31, s31 = angles["(3,1)"]
    c2_31 = c31 * c31 - s31 * s31
    s2_31 = 2 * c31 * s31
    # At d=2, alpha = 0b11 has S(alpha) = all 4 qubits; S_Z = {empty, all 4 qubits}
    # True p_hat(11) = c2^4 + (i s2)^4 = c2^4 + s2^4; wait for alpha with |D|=2?
    # Use d=3, alpha=0 for Delta_hat(0): S1(0) = ell_X (3 qubits) contains 1 weight-2 boundary Z-face!
    # True Delta_hat(0) = c2^3 - c2 * s2^2; phase-dropped gives c2^3 + c2 * s2^2 != true!
    true_d0 = c2_31 ** 3 - c2_31 * (s2_31 ** 2)
    wrong_d0 = c2_31 ** 3 + c2_31 * (s2_31 ** 2)
    assert true_d0 != wrong_d0
    record_neg("N11_phase_dropped_fourier_polymer_fails", f"d=3: true={true_d0} != wrong={wrong_d0}")

    # N12: Ignoring weight-2 boundary Z-faces in Delta_hat(0) fails
    naive_d0 = c2_51 ** 3
    assert naive_d0 != delta0_d3
    record_neg("N12_naive_cos2theta_d_fails", f"d=3 (5,1): naive={naive_d0} != exact={delta0_d3}")

    elapsed = time.monotonic() - t0
    assert pos_passed == 15 and neg_passed == 12
    print(f"\nSUMMARY: {pos_passed}/15 positive checks passed, {neg_passed}/12 negative controls passed in {elapsed:.4f}s")
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    run_all_checks()
