"""Run every check command of README.md once, from the folder that contains this file.
Writes run_all_report.txt: command, exit code, seconds, last lines of output.
Usage: python run_all.py            (all commands)
       python run_all.py quick      (skips the commands marked SLOW)
"""
import os, subprocess, sys, time
here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
PY = sys.executable
D = "order_n2/data/"
R = "independent_check/"
CMDS = [
 # id, slow?, command, text that must appear in the output
 ("E1", 0, [PY, "order_n2/exact_classes.py", "2"], "equal: True"),
 ("E2", 0, [PY, "order_n2/exact_classes.py", "3"], "equal: True"),
 ("E3", 1, [PY, "order_n2/exact_classes.py", "4"], "equal: True"),
 ("E4", 0, [PY, "order_n2/exact_classes_fast.py", "4"], "equal True"),
 ("E5", 1, [PY, "order_n2/exact_classes_fast.py", "5"], "242866775489460553/136048896000000000"),
 ("E6", 0, [PY, R + "exact_pair_sr.py", "4"], "3652990993/2388787200"),
 ("E7", 1, [PY, R + "exact_pair_sr.py", "5"], "242866775489460553/136048896000000000"),
 ("E8", 0, [PY, R + "enum_sr.py", "enum", "2"], "9/8"),
 ("E9", 1, [PY, R + "enum_sr.py", "enum", "3"], "40657/31104"),
 ("E10", 0, [PY, "first_bounds/exact_pair_fast.py", "3"], "True"),
 ("E10b", 1, [PY, "first_bounds/exact_pair_fast.py", "4"], "True"),
 ("E11", 0, [PY, "first_bounds/exact_lb.py", "2", "3"], ""),
 ("E12", 0, [PY, "first_bounds/exact_gen_d.py", "2", "2", "brute"], ""),
 ("I1", 0, [PY, "order_n2/check_identities.py"], "ALL PASS"),
 ("I2", 0, [PY, R + "spot_sr.py"], ""),
 ("I3", 0, [PY, R + "classbound_small.py"], ""),
 ("C1", 0, [PY, "order_n2/l2_constant.py"], "7.210e-08"),
 ("C2", 0, [PY, "first_bounds/explicit_consts.py"], ""),
 ("C3", 0, [PY, "first_bounds/chain_bound.py", "1", "100", "200", "400", "800"], ""),
 ("T1a", 0, [PY, "order_n2/compare_ab.py", D + "planted_ab_n50_seed11.npz"], "all M' != M0"),
 ("T1b", 0, [PY, "order_n2/compare_ab.py", D + "planted_ab_n100_seed12.npz"], "all M' != M0"),
 ("T1c", 0, [PY, "order_n2/compare_ab.py", D + "planted_ab_n200_seed13.npz"], "all M' != M0"),
 ("T1d", 1, [PY, "order_n2/compare_ab.py", D + "planted_ab_n400_seed14.npz"], "all M' != M0"),
 ("T1e", 1, [PY, "order_n2/compare_ab.py", D + "planted_ab_n800_seed15.npz"], "all M' != M0"),
 ("G1", 0, [PY, "order_n2/pattern_sum_big.py", "800"], "sum R"),
 ("G2", 0, [PY, "order_n2/pattern_sum_big.py", "3200"], "sum R"),
 ("G3", 0, [PY, "order_n2/pattern_sum_big.py", "1e4"], "sum R"),
 ("G4", 1, [PY, "order_n2/pattern_sum_big.py", "1e5"], "sum R"),
 ("G5", 1, [PY, "order_n2/pattern_sum_big.py", "1e6"], "sum R"),
 ("U1", 0, [PY, "order_n2/check_upper_structure.py", D + "planted_ab_n100_seed12.npz", "7.46"], "largest block ratio"),
 ("U2", 1, [PY, "order_n2/check_upper_structure.py", D + "planted_ab_n200_seed13.npz", "13.07"], "largest block ratio"),
 ("T2a", 0, [PY, R + "analyze_sr.py", R + "sim_n50_a.npz", R + "sim_n50_b.npz"], ""),
 ("T2b", 0, [PY, R + "analyze_sr.py", R + "sim_n100_a.npz"], ""),
 ("T2c", 0, [PY, R + "analyze_sr.py", R + "sim_n200_a.npz"], ""),
 ("T2d", 0, [PY, R + "typical_sr.py"], ""),
 ("T3", 0, [PY, "first_bounds/summarize.py"], "| 800 |"),
 ("T4", 0, [PY, "first_bounds/typical_table.py"], "400  3600"),
 ("S1", 0, [PY, "order_n2/planted_ab.py", "30", "200", "3", "100", "1"], "E[S|M0]"),
 ("S2", 0, [PY, R + "sim_sr.py", "30", "2000", "7", "run_all_tmp_sim.npz"], "E[S]"),
]
quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
CMDS = [c for c in CMDS if not c[1]] + [c for c in CMDS if c[1]]   # slow commands last
lines = []; nfail = 0; t_all = time.time()
for cid, slow, cmd, must in CMDS:
    if quick and slow:
        lines.append(f"{cid}: SKIPPED (slow)  {' '.join(cmd[1:])}"); continue
    t0 = time.time()
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=6 * 3600, encoding="utf-8", errors="replace")
        out = (p.stdout or "") + (p.stderr or ""); code = p.returncode
    except Exception as e:
        out = repr(e); code = -1
    dt = time.time() - t0
    ok = (code == 0) and (must in out)
    nfail += (not ok)
    tail = [l for l in out.strip().splitlines() if l.strip()][-3:]
    lines.append(f"{cid}: {'PASS' if ok else 'FAIL'}  exit {code}  {dt:.0f} s  python {' '.join(cmd[1:])}")
    lines += ["      " + l[:150] for l in tail]
    print(lines[-len(tail) - 1], flush=True)
for f in ("run_all_tmp_sim.npz", os.path.join("order_n2", "planted_ab_n30_seed1.npz")):
    if os.path.exists(f): os.remove(f)
lines.append(f"TOTAL: {len([c for c in CMDS if not (quick and c[1])])} commands, {nfail} failed, {time.time() - t_all:.0f} s; Python {sys.version.split()[0]}")
open("run_all_report.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
print(lines[-1])
