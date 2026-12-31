# PC-15429 work log (Dec 31, 2026, times CST)

- 11:50. Read the problem statement and the only earlier submission, #8696 (fykuang02; L=6-12; closed as withdrawn, reopening requested), and its revised materials, plus Lezama et al., arXiv:2102.11882.
- 11:55. Hypothesis: the late crossing is set by the hydrodynamic tail meeting an exponentially small finite-size dip (correlation hole), and the energy clock at W=0.5 is quasi-ballistic.
- 12:00. Wrote common.py and ed_run.py: full ED in the zero-magnetization sector, with exact plateaus that include the paired-frequency term for the product of means. Validated against #8696: L=8 t_I 2.24 (theirs 2.31), return t_C 3.49 (3.49); L=10 7.30/9.48 (7.15/9.44).
- 12:03. Launched ED W=0.5: L=6 (1000 samples), L=10 (400), L=12 (400), L=14 (2 x 20).
- 12:15. Wrote typ_run.py: Lanczos typicality, step error <1e-12, for the decay of the longest energy wave and spin wave. L=12 tau_E 4.04 with 3 samples (#8696: 3.82).
- 12:16. Launched typicality W=0.5 L=8-16 (40 samples), L=18 (16), L=20 (10).
- 12:20. L=10 averaged I(t) shows a negative plateau of about -6e-3 for t=10-100, then a ramp back to zero near t_H. Consistent with the correlation hole.
- 12:25. an_hole.py: tail plus GOE-hole fit with t_H fixed from the Gaussian DOS. L=12, 14 predictions are 22.7 and 48.0 against measured 22.4 and 45.4.
- 12:30. Typicality: D_S stays near 0.67 for L>=12, while D_E(L) grows up to L=20 (quasi-ballistic energy). Launched a W=1 control: ED L=8, 10, 12 and typicality L=8-18.
- 12:44. W=1: energy is diffusive (D_E ~0.48) and tau_S/tau_E saturates near 1.75, yet t_I/tau_E keeps growing (2.1, 5.7, 8.5). Fits give chi2 ~1.
- 13:00-13:40. Finished L=14 (W=0.5: 60 samples; W=1: 8 samples, stopped because L=14 ED peaks at ~560 MB). Independent rerun with fresh seeds (verify.sh quick) agrees: L=12 t_I 20.8, fit prediction 20.8.
- 13:40. Wrote the conditional proposition (crossing time = tau_tail [ln(A/h) + O(1)]) with its proof, and the factor decomposition. Built the tables: make_tables.py > results_tables.txt, an_hole.py > results_hole.txt.
