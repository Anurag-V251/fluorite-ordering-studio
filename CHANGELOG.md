# Changelog

Every release is a git tag (`v1.6.3`, `v1.6.2`, `v1.6.1`, `v1.6.0`, `v1.5.0`, `v1.4.0`, `v1.3.0`, `v1.2.1`, `v1.2.0`, ...) on `main`. Each change arrives as a pull request whose
commits are kept, so `git log` shows what changed and when.

## How to go back to an earlier version

```bash
cd ~/fluorite-ordering-studio
git fetch --tags
git checkout v1.2.0          # run the old version (read-only "detached" checkout); restart the app afterwards
git checkout main            # back to the newest version
```

To undo a release on `main` itself (keeps the history, adds a commit that reverses it):

```bash
git log --oneline            # find the merge commit of the release, e.g. "Merge pull request #2 ..."
git revert -m 1 <merge-commit>
git push
```

Run folders keep their own frozen copy of the scripts, so going back never changes a finished run.
To use a new `campaign.py` in an old run folder, copy it into `<run>/scripts/` (the old copy can be put back the
same way). Single runs freeze their scripts the same way (`<single run>/scripts/`).

## 1.6.3 (2026-12-02) - free energies of large cells: no more `BrokenProcessPool`

On a 324-atom cell (e.g. `Ce_21.3`) the campaign's free-energy step printed, for many structures,
`FAILED: worker crashed: BrokenProcessPool: A process in the process pool was terminated abruptly`.
Cause: out of memory. phonopy's `run_mesh` builds the dynamical matrices of all irreducible q-points in one array
(n_q x 3N x 3N complex numbers): 0.84 GB per job for 96 atoms, 2.2 GB for 324, ~5.5 GB for 768, times one job
per core. When the out-of-memory killer stopped one worker, Python's process pool broke and every structure still
running or waiting was written as FAILED.
* `batch_free_energy.py`:
  * `run_mesh_lowmem`: the same q-point mesh, diagonalised a few q-points at a time (at most ~128 MB of
    matrices). Frequencies and F are bit-identical to `run_mesh` (checked for c, t, oIII, m and several cell
    shapes, mock and real calorine). Peak memory per job: 96 atoms 0.84 -> 0.27 GB, 324 atoms 2.2 -> 0.37 GB,
    768 atoms ~5.5 -> 0.76 GB. Also used by `single_runs.py`.
  * `--jobs` is capped by memory: need per structure estimated from the largest phonon supercell
    (`--mem-per-job GB` to set it, `0` = no limit), available memory from the cgroup / SLURM (`--mem`) or free
    memory. The first output line says when it lowers `--jobs`.
  * The default `--jobs` counts the cores this job may use (SLURM / taskset), not all cores of the node.
  * A crashed worker no longer fails the run: structures that never started are queued again, the ones that
    were running are retried in a new pool with half the workers. Only a structure that kills its worker while
    running alone is FAILED, with the reason in `note` (signal; SIGKILL = probably out of memory, with what to do).
    Re-running the same command retries FAILED rows as before.
* Mapping (`map_fluorite.py`, `batch_map.py`) checked as well: not memory hungry (2160 atoms: 0.45 GB); unchanged.
* Tests: `tests/test_pool_recovery.py` (new, ~20 s); the mock calculator can kill its process
  (`MOCK_NEP_KILL`, `MOCK_NEP_KILL_ONCE`) to simulate the out-of-memory killer.
* Revert: `git checkout v1.6.2` (or `git revert -m 1 <merge commit of the 1.6.3 PR>`).

## 1.6.2 (2026-11-27) - faster, visible mapping in `campaign.py prepare`

`prepare` looked stuck at the `batch_map.py` step on a 96-atom cell (1000 orderings x 3 phases = 3000 mappings):
it was only slow and silent.
* `batch_map.py`:
  * The `--jobs` workers are Python processes that import `map_fluorite.py` once and map file after file, instead
    of a new Python (numpy + scipy import) per mapping. About 3x faster on a local disk (48 x 96-atom mappings:
    12 s -> 3.5 s on 4 cores); more on a network filesystem. Outputs and `summary.csv` byte-identical to before.
    `--subprocess` gives the old mode.
  * `--threads N` (default 1): BLAS/OpenMP threads per worker, so `--jobs` workers do not oversubscribe the node.
  * Live progress: every line flushed, with an ETA; `--progress S` prints one line every S s (count, rate, ETA)
    instead of one per run; failures are always printed at once.
  * `summary.csv` is saved every 60 s while running, so a run that is stopped restarts with `--skip-existing`
    where it stopped (before, it was written only at the end and a restart redid everything).
* `campaign.py prepare` shows the mapping progress live (one line every 30 s) instead of only at the end, prints
  progress of the compare_ordering check, and runs with one BLAS thread by default.
* Test: `tests/test_batch_map.sh` (c, t, oIII, m on 2x2x2, 1x2x4, 3x2x2, 1x1x2 cells; same output as
  `--subprocess`; all IDENTICAL; bad input; kill + restart).
* Revert: `git checkout v1.6.1` (or `git revert -m 1 <merge commit of the 1.6.2 PR>`).

## 1.6.1 (2026-11-27) - choose the end points of the formation free energy

* `plot_F_vs_composition.py` and `plot_F_vs_x_html.py`, `--ref formation`:
  * `--end-x A B`: end compositions in % of cations (default 0 100). The reference is the straight line through
    F(A) and F(B), extended outside A..B. A composition not in the CSV stops with the nearest ones listed.
  * `--ends` takes a fixed F in eV/atom besides same / lowest / PHASE, e.g. `--ends=same,-8.2034` (write `--ends=`
    when a value starts with "-"). Useful when an end member did not converge in the campaign.
  * `--ends lowest` warns (terminal and figure note) when it left out a flagged end point.
  * The HTML page: "end x (%)", "end points" (adds "fixed F…") and "fixed F (eV/atom)" controls.
  * Other references and the default formation output are unchanged (peaks CSVs identical to 1.6.0).
* Test: `tests/test_formation_ref.py` (now also end x, fixed F, warnings).
* Revert: `git checkout v1.6.0` (or `git revert -m 1 <merge commit of the 1.6.1 PR>`).

## 1.6.0 (2026-11-26) - New run page, Results table and heatmap (GUI redesign, phase 3 of 3)

* **New run** is one page in six sections (Run, Material, Phases, Relaxation & phonons, Cluster, Review) with a
  section list on the left and a sticky **live estimate** on the right: structures (per phase), chunks, core-hours,
  node-hours, how much of the walltime one chunk uses (gauge) and the wall time with max_concurrent nodes. The
  numbers are those of `campaign.py dry-run` (checked in the tests). Problems (missing inputs, compositions out of
  range, NEP model without an element of the POSCAR) are listed before you press Create. Advanced settings fold away;
  terms such as sec_per_structure, fill, all variants and min_length have tooltips.
  New endpoint `POST /api/runs/estimate`.
* The **NEP model** and the **dopant element** are required when a run is created; the dopant field starts empty
  (no element is assumed; *Copy to new run* keeps the old one).
* **Results**: a **composition × phase heatmap** (colour by progress, lowest ΔF or flagged count; flagged / failed
  dots; click a cell, a row or a column to filter) and a **table with one row per structure** (the newest result,
  reruns included): status chips with counts (clean, flagged, imaginary, unconverged, failed, not run),
  composition and phase filters, search by file or Warren-Cowley value, sortable columns, sticky first column,
  paging, and a download of the **relaxed POSCAR** of each structure. The Attention action *Inspect failed* opens it
  filtered. New endpoint `GET /api/results/rows`. The older per-composition tables are still there, folded.
* The run dashboard shows the heatmap next to the Attention list; a click opens Results filtered.
* **XRD**: the species defaults (replace pairs, every cation →) come from the run's host and dopant instead of Zr/Ce.
* Tests: test_studio.py (rows = state counts, ΔF definition, filters, relaxed POSCAR download, estimate = dry-run
  before and after prepare, NEP required, XRD host/dopant), test_ui.js (New run through the sections with the live
  estimate, heatmap click filters the table, status chip, sorting, downloads).
* Revert: `git checkout v1.5.0` (or `git revert -m 1 <merge commit of the 1.6.0 PR>`).

## 1.5.0 (2026-11-26) - run dashboard: pipeline, side panel, attention, jobs, settings (GUI redesign, phase 2 of 3)

* **Pipeline**: the 7 stages as one row with a live state each (pill with icon + word, short facts, chunk bar on
  Compute). Clicking a stage opens a **side panel**: facts for that stage, where to run it (here / submit to SLURM /
  write the script only), its options, the **equivalent command** (updates while you change options) and, after
  Run, its output. Escape or the scrim closes it. The old stage cards are gone.
* **Plan** has three explicit choices instead of check boxes: *First plan*, *Add new structures* (`--append`) and
  *Re-pack unfinished* (`--force`). Once a plan exists the default is *Add new structures*. Re-pack asks first and
  is **refused while a compute job of this run runs** (here or on SLURM), in the page and in the server.
* **Compute on SLURM** submits only unfinished chunks by default (`--unfinished` ticked; also the server default
  when a caller leaves it out).
* **Rerun flagged** options on the page: which flags (`--what`), imaginary window (`--freq-window`), `--same`,
  `--fmax`, `--steps`, `--start`, and for SLURM `--nodes` and `--walltime`.
* **Confirmations** before every SLURM submission, re-pack, Stop of a job and `scancel` (also on the Jobs page).
* **Attention** list: recovery actions in the order to do them (re-plan with the measured time before resubmitting,
  rerun flagged after compute, inspect failures, merge last), one button each, blocked ones say why.
* **Cluster settings** after creation: edit `[cluster]` (walltime, cores, sec_per_structure, partition, setup ...)
  from the page, or apply the measured sec_per_structure with one button. The old file is kept as
  `campaign.<time>.bak`, campaign.toml gets a comment line, run_record.json gets the new values, the new md5 and a
  history entry with every old → new value. Physics settings still need *Copy to new run*.
  New endpoints `POST /api/runs/settings`, `POST /api/runs/adopt`.
* **Runs made without the app**: *Keep a history* writes run_record.json next to their config (nothing else
  changes), so settings changes and stages are recorded from then on.
* **Jobs** panel of the run: the app's jobs (a SLURM submission shows "submitted N tasks · M active" with the live
  squeue state, not "done") and every SLURM task the app submitted: chunk, structures done, walltime used with the
  projected end (red when it will not fit), node; `scancel` per submission.
* **Log drawer** at the bottom: the newest job of the run (or one you pick), level filter All / Info / Warn / Error,
  remembers open / closed.
* Module files: new option keys `default`, `help`, `choices`, `kind = "choice"`, `confirm` (see `studio/modules.py`).
  Old module files keep working.
* Tests: test_studio.py (SLURM compute defaults to --unfinished and asks first, re-pack refused while compute runs,
  bad choices refused, rerun options reach rerun_flagged.py, settings change + backup + history + md5, physics and
  bad walltime refused, adopting a run), test_ui.js (every stage from its side panel, re-pack confirmation,
  rerun options, log drawer, editing settings, applying the measured time).
* Revert: `git checkout v1.4.0` (or `git revert -m 1 <merge commit of the 1.5.0 PR>`).

## 1.4.0 (2026-11-26) - new look, app shell and run dashboard (GUI redesign, phase 1 of 3)

* New design system (the chosen "mission control" design): one set of colour tokens, light and dark theme
  with a button in the top bar (remembered; first visit follows the system), visible focus rings, tabular
  numbers, status pills with an icon and a word (never colour alone). Every existing page uses it.
* App shell: top bar with icon navigation (Pipeline, New run, Jobs with a running-jobs badge, Results, Plots,
  XRD, Tools, Modules) and where the app runs (host, SLURM found or not, version).
* Run dashboard (Pipeline → a run): run header with a run switcher, the material, NEP model, cluster settings
  and age; a **state strip** with the real counts (structures, clean, flagged, failed, not run, chunks done,
  core-hours used / planned) as KPIs and a stacked bar, and a **Next step** box that says what to do now.
  Pipeline opens the run you used last; *Runs* lists all of them.
* New endpoint `GET /api/run/state?config=…` (studio/state.py): counts, the 7 stages, the SLURM tasks the app
  submitted (read from the sbatch output, live state from squeue/sacct, chunk of each array task), measured
  sec_per_structure, and the recovery actions in the recommended order. It also accepts a run folder or a
  campaign **workdir** (runs made without the app: the config next to the workdir is found).
* Tests: new checks in test_units.py (sbatch output parsing, squeue/sacct merge, cost model), test_studio.py
  (state = scan, measured time = `status --json` of 1.2.1, fake squeue task → running chunk, re-plan before resubmit,
  workdir opens its run) and test_ui.js (state strip, next step, theme button).
* Revert: `git checkout v1.3.0` (or `git revert -m 1 <merge commit of the 1.4.0 PR>`).

## 1.3.0 (2026-11-26)

New **Single runs** page: a few POSCARs + one NEP model, run here or on SLURM.

* `scripts/single_runs.py` (new): NEP relaxation (same settings and convergence check as
  `batch_free_energy.py`), harmonic free energy at one temperature or over a temperature ramp from ONE phonon
  calculation (F_total, F_vib, U_vib including the zero-point energy, ZPE, S, Cv per atom, phonon DOS), powder
  XRD of the structure used with optional references (`xrd_average.py`), comparison plots. Fixed-cell
  harmonic approximation, not quasi-harmonic. Flags imaginary modes, unconverged relaxations and unrelaxed
  inputs. Restartable. Species are read from the POSCARs (nothing assumes Zr/Ce).
* `scripts/plot_harmonic_compare.py` (new): F(T) and ΔF(T) against a chosen reference (a structure, or the
  lowest unflagged F at each T), F_vib / U_vib / S / Cv panels, ΔF at chosen temperatures, phonon DOS,
  comparison CSV, self-contained interactive HTML; PNG / PDF / SVG / EPS for publication.
* Studio: `studio/single.py` (endpoints `/api/single/*`), page `static/pages/22_single.js`, modules
  `plot_harmonic_compare.toml` (Plots page) and `tool_single_runs.toml` (Tools page). `server.py` only gained
  the import and the mixin class. Run folders: `request.json`, `inputs/`, frozen `scripts/`, `run.sh`,
  `job.sbatch`, `results/`.
* Tests: `tests/test_single_runs.py` (analytic Einstein crystal of the mock calorine, c/t/oIII/m x 1x1x1,
  2x2x2, 1x2x4, 3x2x2, flags, restart, plots, XRD only for HfO2, every endpoint incl. SLURM),
  `tests/test_single_ui.js` (the page in Chromium). The existing suites pass unchanged.
* No existing script changed.

## 1.2.1 (2026-11-26)

`campaign.py status` fixed for old and rerun campaigns (`scripts/campaign.py`, md5 in `MD5SUMS.txt`):

* Flags (imaginary modes, unconverged relaxation) now count only the newest row of each structure, as merge
  does. Before, structures fixed by `rerun_flagged.py` were still reported as flagged, and flagged reruns
  were counted twice.
* Measured `sec_per_structure` uses campaign rows only, one per structure (rerun rows use 10x steps and a
  larger phonon cell and biased it), and says when to put it into the config and `plan --force`.
* Counts now match `merge` and the Results page: one headline over all structures (current plan, earlier plan,
  FAILED, not run, prepared but not planned yet).
* Unfinished chunks listed as "not started / partly run / only FAILED left" (the old line
  `unfinished chunks: 0` read like "none"); the most common FAILED notes are printed.
* No crash on old CSVs with missing or odd columns (`n_imaginary_modes = nan`, empty `time_s`, no
  `relax_converged`), on structure files that were moved, or on missing chunk lists; warns when results at
  several temperatures are mixed.
* New `status --json` (same content, for scripts and the Studio).
* Tests: `tests/test_campaign.sh` section 7 (old messy run: `plan --force`, FAILED rows, rerun round,
  unplanned structures, old-style CSV); mock NEP can fail on purpose (`MOCK_NEP_FAIL=<Ce count>`).

Revert just this change: `git revert <merge commit of the 1.2.1 PR>`, or `git checkout v1.2.0 -- scripts/campaign.py`.

## 1.2.0 (2026-11-26)

First version in git: XRD page and `scripts/xrd_average.py` (see README "Changes in 1.2.0" and earlier).
