#!/usr/bin/env python3
"""
batch_free_energy.py on many / large cells: memory and crashed workers   (test only, mock NEP, ~1 min)

  1. run_mesh_lowmem gives exactly the frequencies and free energy of phonopy's run_mesh, for c, t, oIII, m
     and differently shaped supercells (chunks of a few q-points forced).
  2. A worker killed with SIGKILL (what the out-of-memory killer does) no longer fails every pending structure:
     the structures of the broken pool are retried and all finish, with the same numbers as a clean run.
  3. A structure that kills its worker even when it runs alone is FAILED with an actionable note, the others ok.
  4. --mem-per-job / the memory estimate limits --jobs, with a message.

    python tests/test_pool_recovery.py
"""
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
S = ROOT / "scripts"
MOCK = str(ROOT / "tests" / "mock_calorine")
sys.path.insert(0, MOCK)
sys.path.insert(0, str(S))
import batch_free_energy as B  # noqa: E402

FAILS = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg, flush=True)
    if not cond:
        FAILS.append(msg)


def make_cell(phase, rep, n_ce, seed, path):
    from ase.io import read, write
    a = read(str(ROOT / "refs" / f"POSCAR_{phase}"), format="vasp").repeat(rep)
    sym = a.get_chemical_symbols()
    cat = [i for i, s in enumerate(sym) if s != "O"]
    for i in cat:
        sym[i] = "Zr"
    for i in np.random.default_rng(seed).choice(cat, n_ce, replace=False):
        sym[i] = "Ce"
    a.set_chemical_symbols(sym)
    write(str(path), a, format="vasp", direct=True, sort=True)
    lines = path.read_text().split("\n")
    lines[0] = f"Ce{n_ce} | WC_shell1(Ce-Zr)=0.0000 id={seed:04d} phase={phase}"
    path.write_text("\n".join(lines))


def test_lowmem_mesh(tmp):
    print("1. low-memory mesh == phonopy run_mesh")
    from ase.io import read
    from calorine.calculators import CPUNEP
    from calorine.tools import get_force_constants
    (tmp / "nep.txt").write_text("mock\n")
    for phase in ("c", "t", "oIII", "m"):
        for rep in ((1, 1, 1), (1, 2, 1), (2, 1, 2)):
            p = tmp / f"P_{phase}_{''.join(map(str, rep))}"
            make_cell(phase, rep, 2, 1, p)
            at = read(str(p), format="vasp")
            at.calc = CPUNEP(str(tmp / "nep.txt"))
            ph = get_force_constants(at, at.calc, B.auto_supercell(np.array(at.cell), 7.0))
            f_old = np.array(ph.run_mesh(30).frequencies)
            F_old = float(ph.run_thermal_properties(t_min=300, t_max=301, t_step=1).free_energy[0])
            nb = 3 * len(ph.primitive)
            m = B.run_mesh_lowmem(ph, 30, chunk_bytes=3 * 2 * 16 * nb * nb)       # 3 q-points per chunk
            f_new = np.array(m.frequencies)
            F_new = float(ph.run_thermal_properties(t_min=300, t_max=301, t_step=1).free_energy[0])
            check(f_old.shape == f_new.shape and np.array_equal(f_old, f_new) and F_old == F_new,
                  f"{phase:<4} {'x'.join(map(str, rep))} ({len(at)} atoms, {len(m.qpoints)} q): "
                  f"identical frequencies and F ({F_new:.6f} kJ/mol)")


def run_bfe(folder, env_extra, *args):
    env = dict(os.environ, PYTHONPATH=MOCK, OMP_NUM_THREADS="1", **env_extra)
    r = subprocess.run([sys.executable, str(S / "batch_free_energy.py"), str(folder), "--nep",
                        str(folder.parent / "nep.txt"), "--T", "300", "--relax", "--min-length", "6",
                        "--mesh", "20", *map(str, args)], env=env, capture_output=True, text=True, timeout=600)
    return r


def rows_of(csv_path):
    with open(csv_path) as f:
        return {r["file"]: r for r in csv.DictReader(f)}


def test_pool(tmp):
    print("2.-4. crashed workers")
    (tmp / "nep.txt").write_text("mock\n")
    base = tmp / "set"
    k = 0
    for phase in ("c", "t", "oIII", "m"):                      # 12 structures, Ce count 1..3, 24/36-atom cells
        for n_ce, rep in ((1, (1, 1, 2)), (2, (1, 2, 1)), (3, (1, 1, 3))):
            d = base / phase
            d.mkdir(parents=True, exist_ok=True)
            make_cell(phase, rep, n_ce, k, d / f"POSCAR_{k:04d}")
            k += 1
    clean = run_bfe(base, {}, "--jobs", 3, "--out", tmp / "clean.csv")
    ref = rows_of(tmp / "clean.csv")
    check(clean.returncode == 0 and len(ref) == 12 and all(r["status"] == "ok" for r in ref.values()),
          "clean run: 12 ok")

    marks = tmp / "marks"
    marks.mkdir()
    r = run_bfe(base, {"MOCK_NEP_KILL": "2", "MOCK_NEP_KILL_ONCE": str(marks)}, "--jobs", 3,
                "--out", tmp / "once.csv")
    got = rows_of(tmp / "once.csv")
    out = r.stdout
    check("!! a worker process died" in out and "SIGKILL" in out and "retrying them with 1 parallel jobs" in out,
          "one worker killed: message names SIGKILL and the retry with fewer jobs")
    check(len(got) == 12 and all(x["status"] == "ok" for x in got.values()),
          f"all 12 structures finished after the crash ({sum(x['status'] == 'ok' for x in got.values())} ok); "
          "before this fix every structure pending at the crash was FAILED")
    same = all(abs(float(got[f]["F_total_eV_atom"]) - float(ref[f]["F_total_eV_atom"])) < 1e-12 for f in ref)
    check(same, "same F_total as the clean run")
    check(out.count("] ") >= 12 and len([ln for ln in out.split("\n") if ln.startswith("[")]) == 12,
          "each structure reported exactly once")

    r = run_bfe(base, {"MOCK_NEP_KILL": "3"}, "--jobs", 4, "--out", tmp / "always.csv")
    got = rows_of(tmp / "always.csv")
    bad = [x for x in got.values() if x["status"] != "ok"]
    check(len(got) == 12 and len(bad) == 4 and all(x["file"] in {f for f in ref if ref[f]["composition"].startswith("Ce3")}
                                                   for x in bad),
          f"structure that crashes even alone: only the 4 with 3 Ce FAILED ({len(bad)}), 8 ok")
    note = bad[0]["note"] if bad else ""
    check("SIGKILL" in note and "ONLY this structure" in note and "out of memory" in note and "--mem" in note,
          f"FAILED note is actionable: '{note[:150]}...'")
    check(r.returncode == 0, "run finishes normally (exit 0) with the failures in the CSV")
    r2 = run_bfe(base, {}, "--jobs", 4, "--out", tmp / "always.csv")
    got2 = rows_of(tmp / "always.csv")
    check(all(x["status"] == "ok" for x in got2.values()) and "8 already done" in r2.stdout,
          "re-running the same command retries only the failed ones")

    r = run_bfe(base, {}, "--jobs", 4, "--mem-per-job", 1e6, "--out", tmp / "mem.csv")
    check("would not fit" in r.stdout and "running 1 jobs in parallel" in r.stdout,
          "--mem-per-job larger than the memory: jobs lowered, with a message")
    r = run_bfe(base, {}, "--jobs", 4, "--mem-per-job", 0, "--out", tmp / "mem0.csv")
    check("would not fit" not in r.stdout and "4 parallel jobs" in r.stdout, "--mem-per-job 0: no limit")


def test_estimate():
    print("5. memory estimate / helpers")
    e = [B.estimate_job_gb(n) for n in (96, 324, 768, 1500)]
    check(all(x < y for x, y in zip(e, e[1:])), "estimate grows with the phonon supercell: "
          + ", ".join(f"{n} atoms {x:.2f} GB" for n, x in zip((96, 324, 768, 1500), e)))
    avail, src = B.available_memory_gb()
    check(avail is not None and avail > 0, f"available memory found: {avail:.1f} GB ({src})")
    check(1 <= B.usable_cores() <= (os.cpu_count() or 1), f"usable cores {B.usable_cores()}")
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / "P"
        make_cell("m", (2, 1, 3), 2, 0, p)
        from ase.io import read
        at = read(str(p), format="vasp")
        sc = B.auto_supercell(np.array(at.cell), 10.0)
        check(B.phonon_atoms(p, None, 10.0) == len(at) * int(np.prod(sc)),
              f"phonon_atoms: 2x1x3 m cell ({len(at)} atoms), supercell {sc} -> {B.phonon_atoms(p, None, 10.0)} atoms")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as t:
        test_lowmem_mesh(Path(t))
    with tempfile.TemporaryDirectory() as t:
        test_pool(Path(t))
    test_estimate()
    print(f"\n{'ALL PASSED' if not FAILS else f'{len(FAILS)} FAILED'}")
    sys.exit(1 if FAILS else 0)
