#!/usr/bin/env python3
"""
batch_free_energy.py - harmonic free energy at ONE temperature for every POSCAR in a folder
(including sub-folders such as mapped/t, mapped/m, ...), written to one CSV.

Same method and units as thermal_harmonic_nep.py:
    NEP -> calorine CPUNEP -> (optional relaxation) -> phonopy finite displacements
    F_total(T) = E_static + F_vib(T)        [eV/atom], fixed-cell harmonic (not quasi-harmonic)

Usage
    python batch_free_energy.py Ce_33.33 --nep nep.txt --T 300
    python batch_free_energy.py Ce_33.33 --nep nep.txt --T 300 --relax --fmax 1e-3
    python batch_free_energy.py Ce_33.33 --nep nep.txt --T 300 --supercell 2 2 2 --mesh 50

Output  (default  <folder>/free_energy_<T>K.csv), one row per structure:
    file, phase, id, composition, WC values (from the POSCAR's first line),
    E_static, F_vib, F_total, dF_total (meV/atom, relative to the lowest F_total of the same composition),
    entropy, Cv, volume/atom, cell lengths and angles (after relaxation), rms relaxation shift,
    phonon supercell, lowest frequency, number of imaginary modes, status
* Rows are written as soon as each structure finishes; re-running the same command skips
  structures already done (safe to restart after an interruption) and retries failed ones.
* With --relax the relaxed structures are saved to <folder>/relaxed/<same sub-path>.
* Parallel: --jobs N runs N structures at the same time (separate processes, default = all cores),
  each limited to --threads BLAS/OpenMP threads (default 1) so the workers do not oversubscribe the CPU.
* --files-from LIST: only the structures listed in LIST (one path per line, relative to the folder),
  e.g. one chunk of a large campaign (campaign.py); use a separate --out per list.
* Relaxation convergence is checked: max_force_eV_A after relaxing, relax_converged = False (and a note)
  if it is above --fmax after --steps steps.  Such rows are kept but should not be trusted.
* Phonon supercell: by default the smallest repeat with every cell width >= --min-length
  (10 Å), since a fixed 5x5x5 of a 96-atom cell would be 12000 atoms.
* Memory (large cells): the q-point mesh is diagonalised a few q-points at a time (run_mesh_lowmem, same
  numbers as phonopy's run_mesh): ~0.4 GB per job for 324 atoms instead of 2.2 GB.  --jobs is lowered
  automatically when that many jobs would not fit in the memory of the job (SLURM --mem, cgroup limit or
  free memory; --mem-per-job GB to set the need yourself, 0 = no limit).
* Crashed workers: if a worker process is killed (out-of-memory killer, segfault), the structures that were
  running or waiting are retried in a new pool with half the workers; only a structure that kills its worker
  while running ALONE is written as FAILED, with the reason (e.g. SIGKILL = probably out of memory).
"""
from __future__ import annotations

import argparse
import csv
import fnmatch
import multiprocessing as mp
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

CSV_COLS = [
    "file", "phase", "id", "composition", "WC",
    "T_K", "E_static_eV_atom", "F_vib_eV_atom", "F_total_eV_atom", "dF_total_meV_atom",
    "entropy_J_molK_atom", "Cv_J_molK_atom",
    "n_atoms", "volume_A3_atom", "a_A", "b_A", "c_A", "alpha_deg", "beta_deg", "gamma_deg",
    "relaxed", "rms_relax_shift_A", "phonon_supercell", "min_freq_THz", "n_imaginary_modes",
    "status", "note", "time_s",
    "max_force_eV_A", "relax_converged",
]


# --------------------------------------------------------------------------- files / labels
def find_structures(folder: Path, pattern: str, skip_dirs: set[str]) -> list[Path]:
    out = []
    for root, dirs, files in os.walk(folder):
        dirs[:] = sorted(d for d in dirs if d not in skip_dirs and not d.startswith("."))
        for f in sorted(files):
            if fnmatch.fnmatch(f, pattern):
                out.append(Path(root) / f)
    return out


def parse_title(path: Path) -> dict:
    """composition, WC values, id and phase from the first line written by the other scripts"""
    first = path.open().readline().strip()
    info = {"composition": "", "WC": "", "id": "", "phase": "parent"}
    if "|" in first:
        info["composition"] = first.split("|")[0].strip()
    info["WC"] = " ".join(re.findall(r"WC_shell\d+\([^)]*\)=[+-]?[\d.]+", first))
    m = re.search(r"id=(\d+)", first)
    if m:
        info["id"] = m.group(1)
    m = re.search(r"phase=([^\s|]+)", first)
    if m:
        info["phase"] = m.group(1)
    return info


def auto_supercell(cell: np.ndarray, min_length: float) -> list[int]:
    widths = 1.0 / np.linalg.norm(np.linalg.inv(cell), axis=0)        # perpendicular widths
    return [max(1, int(np.ceil(min_length / w - 1e-6))) for w in widths]


# --------------------------------------------------------------------------- memory
MESH_CHUNK_BYTES = 128 * 2 ** 20          # dynamical matrices held at once by run_mesh_lowmem


def run_mesh_lowmem(phonon, mesh, chunk_bytes: int = MESH_CHUNK_BYTES):
    """phonon.run_mesh(mesh) with bounded memory; returns the same Mesh object, same frequencies.

    Recent phonopy builds the dynamical matrices of ALL irreducible q-points in one array
    (n_q x 3N x 3N complex): 2 GB for a 324-atom cell with mesh 100, which kills parallel workers
    (out of memory -> BrokenProcessPool).  Here the q-points of the same mesh are diagonalised a few
    at a time and the frequencies put into the mesh, so thermal properties / DOS work as before.
    """
    phonon.init_mesh(mesh)
    m = phonon.mesh
    if not hasattr(m, "_frequencies"):                      # unknown phonopy layout: plain run_mesh
        return phonon.run_mesh(mesh)
    q = np.asarray(m.qpoints, dtype=float)
    nb = 3 * len(phonon.primitive)
    step = max(1, int(chunk_bytes // (2 * 16 * nb * nb)))  # dynamical matrix + eigen workspace
    freqs = np.empty((len(q), nb), dtype="double")
    for i in range(0, len(q), step):
        res = phonon.run_qpoints(q[i:i + step])
        f = getattr(res, "frequencies", None)
        if f is None:                                        # phonopy < 2.x API: run_qpoints returns None
            f = phonon.get_qpoints_dict()["frequencies"]
        freqs[i:i + step] = np.asarray(f, dtype="double")
    m._frequencies = freqs
    return m


def estimate_job_gb(n_atoms_phonon: int) -> float:
    """peak memory of one worker for an n-atom phonon supercell, GB, incl. a 30 % margin.
    Measured peaks (calorine 4.1, phonopy 4.13, 1 thread, with run_mesh_lowmem): 96 atoms 0.27 GB,
    324 atoms 0.37 GB, 768 atoms 0.76 GB  (~0.27 GB + 8.6e-7 GB x N^2: force constants, displaced cells)."""
    n = max(1, int(n_atoms_phonon))
    return 1.3 * (0.27 + 8.6e-7 * n * n)


def available_memory_gb() -> tuple[float | None, str]:
    """memory this job may use: cgroup limit (SLURM --mem), SLURM env, else MemAvailable"""
    cands = []
    for f in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            v = Path(f).read_text().strip()
            if v.isdigit() and int(v) < 2 ** 60:
                cands.append((int(v) / 1e9, f"cgroup limit {f}"))
        except OSError:
            pass
    try:                                                     # cgroup v2 of this process (SLURM job step)
        rel = [ln.split("::", 1)[1] for ln in Path("/proc/self/cgroup").read_text().split("\n") if "::" in ln]
        if rel:
            p = Path("/sys/fs/cgroup") / rel[0].lstrip("/")
            for d in [p, *p.parents]:
                f = d / "memory.max"
                if f.is_file():
                    v = f.read_text().strip()
                    if v.isdigit():
                        cands.append((int(v) / 1e9, f"cgroup limit {f}"))
                if d == Path("/sys/fs/cgroup"):
                    break
    except OSError:
        pass
    mpn = os.environ.get("SLURM_MEM_PER_NODE")
    if mpn and mpn.isdigit():
        cands.append((int(mpn) / 1024, "SLURM_MEM_PER_NODE"))
    mpc, cpn = os.environ.get("SLURM_MEM_PER_CPU"), os.environ.get("SLURM_CPUS_ON_NODE")
    if mpc and mpc.isdigit() and cpn and cpn.isdigit():
        cands.append((int(mpc) * int(cpn) / 1024, "SLURM_MEM_PER_CPU x SLURM_CPUS_ON_NODE"))
    try:
        for ln in Path("/proc/meminfo").read_text().split("\n"):
            if ln.startswith("MemAvailable:"):
                cands.append((int(ln.split()[1]) / 2 ** 20 * 1.073741824, "free memory (MemAvailable)"))
    except OSError:
        pass
    return min(cands) if cands else (None, "unknown")


def usable_cores() -> int:
    """cores this process may run on (SLURM / taskset), not all cores of the node"""
    try:
        return len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def phonon_atoms(path: Path, supercell, min_length: float) -> int:
    """atoms in the phonon supercell of one POSCAR (unrelaxed cell; relaxation changes it only slightly)"""
    lines = path.read_text().split("\n")
    scale = float(lines[1].split()[0])
    cell = np.array([[float(x) for x in lines[i].split()[:3]] for i in (2, 3, 4)]) * (scale if scale > 0 else 1)
    counts = lines[6].split() if not lines[5].split()[0].lstrip("+-").isdigit() else lines[5].split()
    n = sum(int(c) for c in counts)
    sc = supercell or auto_supercell(cell, min_length)
    return n * int(np.prod(sc))


# --------------------------------------------------------------------------- calculation
def free_energy_at_T(path, nep_file, T, supercell, min_length, mesh, relax, fmax, fixed_cell,
                     relaxed_out, steps=2000):
    from ase.io import read, write
    from ase.units import kJ, mol
    from calorine.calculators import CPUNEP
    from calorine.tools import get_force_constants, relax_structure

    atoms = read(str(path), format="vasp")
    atoms.calc = CPUNEP(nep_file)
    start = atoms.get_positions().copy()
    rms_shift = 0.0
    converged = ""
    if relax:
        relax_structure(atoms, fmax=fmax, steps=steps, minimizer="lbfgs", constant_cell=fixed_cell,
                        logfile=None)
        d = atoms.get_positions() - start
        d -= d.mean(axis=0)
        rms_shift = float(np.sqrt((d ** 2).sum(axis=1).mean()))
        if relaxed_out is not None:
            relaxed_out.parent.mkdir(parents=True, exist_ok=True)
            write(str(relaxed_out), atoms, format="vasp", direct=True, sort=False)
            # put the original first line (composition, WC, id, phase) back; works for every ASE version
            title = path.open().readline().strip() + f" | relaxed with {Path(nep_file).name}"
            lines = relaxed_out.read_text().split("\n")
            lines[0] = title
            relaxed_out.write_text("\n".join(lines))

    e_static = atoms.get_potential_energy() / len(atoms)
    max_force = float(np.linalg.norm(atoms.get_forces(), axis=1).max())
    if relax:
        if not fixed_cell:                       # what the optimiser checks: atom forces + cell "forces" of the filter
            from ase.filters import FrechetCellFilter
            g = FrechetCellFilter(atoms).get_forces()
            max_force = float(np.linalg.norm(g, axis=1).max())
        converged = bool(max_force <= 1.0001 * fmax)

    sc = supercell or auto_supercell(np.array(atoms.cell), min_length)
    phonon = get_force_constants(atoms, atoms.calc, sc)
    mesh_result = run_mesh_lowmem(phonon, mesh)
    # phonopy includes t_max; a 1 K window around T is enough
    tp = phonon.run_thermal_properties(t_min=T, t_max=T + 1.0, t_step=1.0)
    temps = np.asarray(tp.temperatures, dtype=float)
    k = int(np.argmin(np.abs(temps - T)))
    n_prim = len(phonon.primitive)
    f_vib = float(np.asarray(tp.free_energy)[k]) * kJ / mol / n_prim
    s_atom = float(np.asarray(tp.entropy)[k]) / n_prim
    cv_atom = float(np.asarray(tp.heat_capacity)[k]) / n_prim

    freqs = np.asarray(mesh_result.frequencies)
    lengths = atoms.cell.lengths()
    angles = atoms.cell.angles()
    return {
        "T_K": float(temps[k]),
        "E_static_eV_atom": e_static,
        "F_vib_eV_atom": f_vib,
        "F_total_eV_atom": e_static + f_vib,
        "entropy_J_molK_atom": s_atom,
        "Cv_J_molK_atom": cv_atom,
        "n_atoms": len(atoms),
        "volume_A3_atom": atoms.get_volume() / len(atoms),
        "a_A": lengths[0], "b_A": lengths[1], "c_A": lengths[2],
        "alpha_deg": angles[0], "beta_deg": angles[1], "gamma_deg": angles[2],
        "relaxed": relax,
        "rms_relax_shift_A": rms_shift,
        "phonon_supercell": "x".join(map(str, sc)),
        "min_freq_THz": float(freqs.min()),
        "n_imaginary_modes": int(np.count_nonzero(freqs < -0.05)),
        "max_force_eV_A": max_force,
        "relax_converged": converged,
    }


def run_one(job: dict) -> dict:
    """one structure, executed in a worker process; never raises"""
    path, folder = Path(job["path"]), Path(job["folder"])
    rel = str(path.relative_to(folder))
    info = parse_title(path)
    row = {"file": rel, **info, "status": "ok", "note": ""}
    t0 = time.time()
    try:
        res = free_energy_at_T(path, job["nep"], job["T"], job["supercell"], job["min_length"], job["mesh"],
                               job["relax"], job["fmax"], job["fixed_cell"],
                               folder / "relaxed" / rel if job["relax"] else None, job.get("steps", 2000))
        row.update(res)
        notes = []
        if res["relax_converged"] is False:
            notes.append(f"relaxation NOT converged (max force {res['max_force_eV_A']:.2e} > fmax "
                         f"{job['fmax']:g} after {job.get('steps', 2000)} steps)")
        if res["n_imaginary_modes"] > 0:
            notes.append("imaginary modes: harmonic F not reliable (structure may be unstable in this phase)")
        row["note"] = "; ".join(notes)
    except Exception as exc:                                         # keep going with the next file
        row.update(status="FAILED", note=f"{type(exc).__name__}: {exc}".replace("\n", " ")[:300], T_K=job["T"])
    row["time_s"] = f"{time.time() - t0:.1f}"
    return row


def describe(row: dict) -> str:
    if row["status"] != "ok":
        return f"FAILED: {row['note']}"
    return (f"F = {row['F_total_eV_atom']:.6f} eV/atom  (E0 {row['E_static_eV_atom']:.6f}, "
            f"Fvib {row['F_vib_eV_atom']:+.6f}), sc {row['phonon_supercell']}, imag {row['n_imaginary_modes']}"
            + ("  RELAX NOT CONVERGED" if row.get("relax_converged") is False else ""))


# --------------------------------------------------------------------------- parallel runs that survive crashes
_START_Q = None


def _worker_init(q) -> None:
    global _START_Q
    _START_Q = q
    try:                                   # die with the parent (scancel / kill must not leave orphans; Linux)
        import ctypes
        ctypes.CDLL("libc.so.6", use_errno=True).prctl(1, 15)              # PR_SET_PDEATHSIG, SIGTERM
    except Exception:                      # noqa: BLE001  not Linux: nothing to do
        pass


def _run_tracked(job: dict) -> dict:
    """run_one in a pool worker; tells the main process first which structure this worker started"""
    if _START_Q is not None:
        _START_Q.put((job["idx"], os.getpid()))
    return run_one(job)


def _signal_text(codes: list[int]) -> str:
    import signal
    out = []
    for c in sorted(set(codes)):
        if c < 0:
            try:
                out.append(f"killed by {signal.Signals(-c).name} (signal {-c})")
            except ValueError:
                out.append(f"killed by signal {-c}")
        else:
            out.append(f"exit code {c}")
    return ", ".join(out) or "exit status unknown"


def crash_note(codes: list[int], alone: bool, est_gb: float | None) -> str:
    why = _signal_text(codes)
    oom = (not codes) or any(c == -9 for c in codes)
    txt = f"worker process {why}"
    if alone:
        txt += " while computing ONLY this structure"
    if oom:
        txt += ("; most likely out of memory (SIGKILL is what the out-of-memory killer sends; under SLURM the "
                "job's .err file / `sacct` shows 'oom-kill')")
        if est_gb:
            txt += f"; estimated need ~{est_gb:.1f} GB for this structure"
        txt += ": request more memory (--mem) or use fewer --jobs, or a smaller --mesh / --min-length"
    return txt


def run_parallel(work: list[dict], jobs: int, report, folder: Path, T: float) -> None:
    """Compute all jobs in a spawn process pool.  When a worker dies (out of memory, segfault, ...) the
    pool breaks and every unfinished future fails with BrokenProcessPool.  Then:
    * structures that never started are simply queued again;
    * structures that were running when it broke are retried, in a new pool with half the workers;
    * a structure that kills its worker while it is the ONLY one running is reported FAILED (with why)."""
    from concurrent.futures.process import BrokenProcessPool
    ctx = mp.get_context("spawn")                                # fresh interpreters: safe with OpenMP
    for i, job in enumerate(work):
        job["idx"] = i
    pending = list(work)
    workers = jobs
    while pending:
        workers = max(1, min(workers, len(pending)))
        q = ctx.Queue()
        ex = ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_worker_init, initargs=(q,))
        futures = {ex.submit(_run_tracked, job): job for job in pending}
        procs = list(getattr(ex, "_processes", {}).values())    # for the exit codes (best effort)
        finished, broken = set(), False
        for fut in as_completed(futures):
            job = futures[fut]
            try:
                row = fut.result()
            except BrokenProcessPool:
                broken = True
                continue
            except Exception as exc:                             # noqa: BLE001  (e.g. a job that cannot be sent)
                p = Path(job["path"])
                row = {"file": str(p.relative_to(folder)), **parse_title(p), "status": "FAILED",
                       "note": f"{type(exc).__name__}: {exc}"[:300], "T_K": T, "time_s": ""}
            finished.add(job["idx"])
            report(row)
        started = set()
        while True:
            try:
                idx, _pid = q.get(timeout=0.2)
                started.add(idx)
            except Exception:                                    # noqa: BLE001  queue empty
                break
        procs = procs or list(getattr(ex, "_processes", {}).values())
        ex.shutdown(wait=True, cancel_futures=True)
        q.close()
        if not broken:
            pending = [j for j in pending if j["idx"] not in finished]   # nothing left normally
            if pending:                                          # should not happen; avoid an endless loop
                for job in pending:
                    p = Path(job["path"])
                    report({"file": str(p.relative_to(folder)), **parse_title(p), "status": "FAILED",
                            "note": "not run (pool stopped)", "T_K": T, "time_s": ""})
            break
        codes = [pr.exitcode for pr in procs if pr.exitcode not in (None, 0)]
        left = [j for j in pending if j["idx"] not in finished]
        running = [j for j in left if j["idx"] in started]
        if workers == 1 and not running and left:                # start message lost: pool of 1 runs in order
            running = left[:1]
        if workers == 1:
            for job in running:                                  # it was alone: this structure is the cause
                p = Path(job["path"])
                est = job.get("est_gb")
                report({"file": str(p.relative_to(folder)), **parse_title(p), "status": "FAILED",
                        "note": crash_note(codes, True, est)[:400], "T_K": T, "time_s": ""})
            pending = [j for j in left if j not in running]
            if pending:
                print(f"!! retrying the other {len(pending)} structure(s), 1 at a time", flush=True)
        else:
            new = max(1, workers // 2)
            print(f"!! a worker process died ({_signal_text(codes)}; "
                  f"{'probably out of memory' if (not codes or -9 in codes) else 'see above'}). "
                  f"{len(running)} structure(s) were running, {len(left) - len(running)} waiting: "
                  f"retrying them with {new} parallel jobs instead of {workers}", flush=True)
            workers = new
            pending = left


# --------------------------------------------------------------------------- CSV
def read_done(csv_path: Path) -> list[dict]:
    if not csv_path.exists():
        return []
    with csv_path.open() as f:
        return list(csv.DictReader(f))


def append_row(csv_path: Path, row: dict) -> None:
    new = not csv_path.exists()
    if not new:                                   # CSV from an older version (fewer columns): rewrite its header
        with csv_path.open() as f:
            header = f.readline().strip().split(",")
        if header != CSV_COLS:
            old = read_done(csv_path)
            with csv_path.open("w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=CSV_COLS)
                w.writeheader()
                w.writerows({k: r.get(k, "") or "" for k in CSV_COLS} for r in old)
    with csv_path.open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        if new:
            w.writeheader()
        w.writerow({k: fmt(row.get(k, "")) for k in CSV_COLS})


def fmt(v):
    if isinstance(v, float):
        return f"{v:.10g}"
    return v


def finalize(csv_path: Path) -> list[dict]:
    """fill dF_total (meV/atom vs the lowest F_total of the same composition) and sort"""
    rows = list({r["file"]: r for r in read_done(csv_path)}.values())   # latest row per file (retries)
    best = {}
    for r in rows:
        if r["status"] == "ok":
            f = float(r["F_total_eV_atom"])
            best[r["composition"]] = min(best.get(r["composition"], f), f)
    for r in rows:
        if r["status"] == "ok":
            r["dF_total_meV_atom"] = f"{1000 * (float(r['F_total_eV_atom']) - best[r['composition']]):.4f}"
    rows.sort(key=lambda r: (r["composition"], r["status"] != "ok",
                             float(r["F_total_eV_atom"]) if r["status"] == "ok" else 0.0))
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS)
        w.writeheader()
        w.writerows({k: r.get(k, "") or "" for k in CSV_COLS} for r in rows)
    return rows


# --------------------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="e.g. Ce_33.33 (sub-folders such as mapped/* are included)")
    ap.add_argument("--nep", required=True, help="NEP model file (nep.txt)")
    ap.add_argument("--T", type=float, required=True, help="temperature in K")
    ap.add_argument("--glob", default="POSCAR*", help="file-name pattern (default POSCAR*)")
    ap.add_argument("--supercell", type=int, nargs=3, metavar=("NX", "NY", "NZ"),
                    help="phonon supercell (default: automatic from --min-length)")
    ap.add_argument("--min-length", type=float, default=10.0,
                    help="automatic supercell: every width >= this many Å (default 10)")
    ap.add_argument("--mesh", type=int, default=100, help="phonopy q-point mesh density (default 100)")
    ap.add_argument("--relax", action="store_true", help="relax with the NEP before phonons")
    ap.add_argument("--fmax", type=float, default=1e-4, help="relaxation force threshold, eV/Å")
    ap.add_argument("--fixed-cell", action="store_true", help="relax positions only, keep the cell")
    ap.add_argument("--steps", type=int, default=2000, help="max relaxation steps (default 2000)")
    ap.add_argument("--files-from", metavar="LIST",
                    help="only the structures listed in LIST (one path per line, relative to FOLDER)")
    ap.add_argument("--out", help="CSV file (default <folder>/free_energy_<T>K.csv)")
    ap.add_argument("--skip-dirs", nargs="*", default=["relaxed"], help="sub-folders to ignore")
    ap.add_argument("--jobs", type=int, default=None,
                    help="structures computed in parallel (default: usable cores // --threads); lowered "
                         "automatically when the memory is not enough for that many (see --mem-per-job)")
    ap.add_argument("--threads", type=int, default=1, help="BLAS/OpenMP threads per job (default 1)")
    ap.add_argument("--mem-per-job", type=float, default=None, metavar="GB",
                    help="memory one structure needs, to limit --jobs to what fits in the memory of the job "
                         "(SLURM --mem / cgroup limit, else free memory); default: estimated from the largest "
                         "phonon supercell; 0 = no limit")
    a = ap.parse_args()
    jobs = a.jobs or max(1, usable_cores() // a.threads)

    folder = Path(a.folder)
    if not folder.is_dir():
        sys.exit(f"{folder} is not a folder")
    if not Path(a.nep).is_file():
        sys.exit(f"NEP file {a.nep} not found")
    T_tag = f"{a.T:g}"
    csv_path = Path(a.out) if a.out else folder / f"free_energy_{T_tag}K.csv"

    if a.files_from:
        files = []
        for line in Path(a.files_from).read_text().split("\n"):
            line = line.strip()
            if line and not line.startswith("#"):
                p = folder / line
                if not p.is_file():
                    sys.exit(f"{a.files_from}: {p} not found")
                files.append(p)
    else:
        files = find_structures(folder, a.glob, set(a.skip_dirs))
    done = {r["file"] for r in read_done(csv_path) if r["status"] == "ok"}     # failed ones are retried
    todo = [p for p in files if str(p.relative_to(folder)) not in done]
    jobs = min(jobs, max(1, len(todo)))
    est_gb = {}
    for p in todo:
        try:
            est_gb[str(p)] = estimate_job_gb(phonon_atoms(p, a.supercell, a.min_length))
        except (OSError, ValueError, IndexError):
            pass
    need = a.mem_per_job if a.mem_per_job is not None else max(est_gb.values(), default=0.0)
    mem_msg = ""
    if need > 0 and jobs > 1:
        avail, src = available_memory_gb()
        if avail:
            fit = max(1, int(0.9 * avail / need))
            if fit < jobs:
                mem_msg = (f"\n  memory: {jobs} jobs x ~{need:.1f} GB would not fit in {avail:.0f} GB ({src}); "
                           f"running {fit} jobs in parallel.  Ask for more memory (e.g. sbatch --mem) for more.")
                jobs = fit
    print(f"{len(files)} structures in {folder} (incl. sub-folders), {len(files) - len(todo)} already done in "
          f"{csv_path.name}, {len(todo)} to do;  T = {T_tag} K,  relax = {a.relax},  "
          f"{jobs} parallel jobs x {a.threads} thread(s)" + mem_msg, flush=True)

    common = dict(folder=str(folder), nep=a.nep, T=a.T, supercell=a.supercell, min_length=a.min_length,
                  mesh=a.mesh, relax=a.relax, fmax=a.fmax, fixed_cell=a.fixed_cell, steps=a.steps)
    work = [dict(common, path=str(p), est_gb=est_gb.get(str(p))) for p in todo]

    def report(n, row):
        append_row(csv_path, row)                                   # only the main process writes the CSV
        print(f"[{n}/{len(todo)}] {row['file']:<45} {row['phase']:<7} {row['WC']:<26} {describe(row)}  "
              f"({row['time_s']} s)", flush=True)

    t_start = time.time()
    if jobs == 1:
        for n, job in enumerate(work, 1):
            report(n, run_one(job))
    else:
        # limit threads in the workers BEFORE they start (they read these when importing numpy / NEP)
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ[var] = str(a.threads)
        counter = iter(range(1, len(work) + 1))
        run_parallel(work, jobs, lambda row: report(next(counter), row), folder, a.T)
    if todo:
        print(f"\nwall time {time.time() - t_start:.0f} s for {len(todo)} structures")

    rows = finalize(csv_path)
    ok = [r for r in rows if r["status"] == "ok"]
    print(f"\n{len(ok)} ok, {len(rows) - len(ok)} failed -> {csv_path}")
    if ok:
        print("\nlowest F_total per phase (meV/atom above the overall lowest of the same composition):")
        seen = {}
        for r in ok:
            key = (r["composition"], r["phase"])
            if key not in seen:
                seen[key] = r
        for (comp, ph), r in sorted(seen.items(), key=lambda kv: float(kv[1]["dF_total_meV_atom"])):
            print(f"  {comp:<14} {ph:<8} {float(r['dF_total_meV_atom']):8.2f}   {r['WC']:<26} {r['file']}")


if __name__ == "__main__":
    main()
