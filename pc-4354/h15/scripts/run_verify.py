#!/usr/bin/env python3
import json, subprocess, sys

cases = [
    ("3x3_torus_U0_closed", ["--Lx", "3", "--Ly", "3", "--bc_x", "periodic", "--bc_y", "periodic", "--U", "0", "--tp", "-0.2", "--nup", "1", "--ndn", "1"]),
    ("3x3_torus_U8_44",     ["--Lx", "3", "--Ly", "3", "--bc_x", "periodic", "--bc_y", "periodic", "--U", "8", "--tp", "-0.2", "--nup", "4", "--ndn", "4"]),
    ("4x2_cyl_U8_33",       ["--Lx", "4", "--Ly", "2", "--bc_x", "open",     "--bc_y", "periodic", "--U", "8", "--tp", "-0.2", "--nup", "3", "--ndn", "3"]),
    ("4x3_cyl_U8_22",       ["--Lx", "4", "--Ly", "3", "--bc_x", "open",     "--bc_y", "periodic", "--U", "8", "--tp", "-0.2", "--nup", "2", "--ndn", "2"]),
]

for name, args in cases:
    ed = json.loads(subprocess.check_output(["python3", "/workspace/pc4354-h15/scripts/ed_verify.py"] + args, text=True))
    out_path = f"/workspace/pc4354-h15/results/verify_{name}.json"
    subprocess.check_output(
        ["python3", "/workspace/pc4354-h15/scripts/dmrg_h15.py"] + args + ["--chis", "400", "--max_sweeps", "25", "--out", out_path],
        text=True,
    )
    with open(out_path) as f:
        dr = json.load(f)["records"][-1]
    dE = abs(ed["E0"] - dr["E0"])
    dP = abs(ed["P_L"] - dr["P_L"])
    dPc = abs(ed["P_L_conn"] - dr["P_L_conn"])
    dQ = abs((ed["Q_L"] or 0.0) - (dr["Q_L"] or 0.0))
    dCd00 = abs(ed["Cd_00"] - dr["Cd_00"])
    dCd01 = abs(ed["Cd_01"] - dr["Cd_01"])
    print(f"=== {name} ===", flush=True)
    print(f"  ED   : E0={ed['E0']:.12f}  P_L={ed['P_L']:.10e}  P_L_conn={ed['P_L_conn']:.10e}  Q_L={ed['Q_L']}  max|Cd_conn|={ed['max_abs_Cd_conn']:.3e}", flush=True)
    print(f"  DMRG : E0={dr['E0']:.12f}  P_L={dr['P_L']:.10e}  P_L_conn={dr['P_L_conn']:.10e}  Q_L={dr['Q_L']}  max|Cd_conn|={dr['max_abs_Cd_conn']:.3e}", flush=True)
    print(f"  DIFF : |dE|={dE:.3e}  |dP_L|={dP:.3e}  |dP_L_conn|={dPc:.3e}  |dQ_L|={dQ:.3e}  |dCd00|={dCd00:.3e}  |dCd01|={dCd01:.3e}", flush=True)
