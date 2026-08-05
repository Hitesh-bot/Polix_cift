# POLIX Blind Transient Search

A blind search for fast transients (GRBs, magnetar flares, and similar) in
*XPoSat*/POLIX data.

This is a **port of CIFT** — the CZTI Interface for Fast Transients
(Sharma et al. 2021) — to POLIX. Almost all of the science code is CIFT's,
reused unchanged; only the data-ingest layer is POLIX-specific.

---

## Quick start

```bash
conda activate polix
cd /home/growth/hitesh/POLIX/cift/CZTI-fast-transients/blind_search/polix

# check everything works                 (~3 min)
python test_pipeline.py --file <events.fits> --mkf <hk.mkf> --quick

# search one observation                 (~11 min)
python polix_trigger.py

# rank the candidates                    (seconds)
python POLIXCandidateRanker.py
```

`polix_trigger.py` needs no arguments — it reads everything from
`../config.yaml` and can be run from any directory.

---

## Requirements

Use the `polix` conda environment. The `base` environment is missing
`sortedcontainers`, which `Lightcurve.py` imports.

```bash
conda activate polix
```

Needed: `numpy`, `scipy`, `astropy`, `pandas`, `pyyaml`, `matplotlib`,
`sortedcontainers`.

---

## Configuration

Everything lives in **`../config.yaml`**, under keys prefixed `polix_`.
Nothing there is visible to CZTI or Veto, which read `czt_*` / `veto_*` and
the unprefixed keys, so the two instruments share one file without
interfering.

### Moving to another machine

Edit **two keys** and nothing else:

```yaml
polix_data_dir:   '/path/to/polix/data'      # where event + HK files live
polix_output_dir: '/path/to/polix/results'   # where products are written
```

Relative paths elsewhere resolve against these, so the pipeline runs from any
working directory.

### The settings you are most likely to touch

| Key | Default | What it does |
|---|---|---|
| `polix_algorithms` | all four | which algorithms run |
| `polix_algo_plot` | `true` | write per-algorithm diagnostic PDFs |
| `polix_time_bins` | 0.064 … 16.384 | search timescales |
| `polix_energy_bands` | `{0: [8, 30]}` | search band, keV |
| `polix_cutoff` | 2 | light curves that must agree, of 5 |
| `polix_filterwidth` | 100 | detrending window, seconds |
| `polix_superevent_group_time` | 100 | events closer than this are one candidate |
| `polix_result_dir` | `{orbit}` | product tree; **keep `{orbit}`** |

Two cautions are worth repeating from the comments in the file itself:

- **Keep `{orbit}` in `polix_result_dir`.** Algorithm plots are named without
  the observation in the filename, so a shared directory means each
  observation overwrites the previous one's plots.
- **Do not run `polix_algorithms: [TopN]` alone.** Candidates composed
  entirely of Top-N detections are discarded by CIFT's rule, so that
  configuration produces zero candidates by construction. The pipeline warns
  you.

---

## Running

### One observation

```bash
python polix_trigger.py
```

Uses `polix_event_file` / `polix_mkf_file` from the config. To search a
different observation:

```bash
python polix_trigger.py --file <events.fits> --mkf <hk.mkf>
```

Either may be an absolute path, or a bare filename looked up in
`polix_data_dir`. Takes about **11 minutes** for a day-long pointing.

Expected output on the reference observation:

```
Splits: 14 good windows, 65470 s of 87533 s (74.8%)
  Nsigma (EN): 30 events    TopN (ET): 107 events
  SumThreshold (ES): 44     Cumsum (EC): 29
  TOTAL : 210  ->  23 candidates
```

### Many observations

```bash
# see what would run, without running it
python bulk_run.py --dry-run

# process everything on 8 cores
python bulk_run.py --ncores 8

# try two first
python bulk_run.py --ncores 2 --limit 2
```

`bulk_run.py` finds every event file in `polix_data_dir`, pairs it with its
housekeeping file, and runs them in parallel.

**It is resumable.** Each processed observation writes a row to the `orbits`
table; already-processed observations are skipped, so a run interrupted at
120 of 180 resumes at 121. Use `--reprocess` to force a re-run — it is
idempotent, not destructive.

| Option | Effect |
|---|---|
| `--ncores N` | worker processes (default 4) |
| `--data-dir D` | override `polix_data_dir` |
| `--limit N` | process at most N observations |
| `--reprocess` | ignore the resume check |
| `--dry-run` | list and stop |

**Scale.** About 11 min and 363 MB per observation. For ~180 daily pointings
(6 months): roughly 4 hours on 8 cores, ~65 GB. Storage is dominated by the
280 algorithm PDFs — set `polix_algo_plot: false` for a first pass and
regenerate plots only for candidates worth inspecting.

### Ranking

```bash
python POLIXCandidateRanker.py
```

Scores each candidate on significance, coincidence, detector participation,
algorithm agreement, whether a T90 was measured, and distance from SAA, then
sorts into PLATINUM / GOLD / SILVER / BRONZE / REJECT. Writes
`POLIX_ranked_candidates.csv` next to the database.

> The weights are **heuristic and uncalibrated**. Treat the ranking as a way
> to order the vetting queue, not as a statistical statement. See
> *Known issues* below.

---

## Testing

```bash
python test_pipeline.py --file <events.fits> --mkf <hk.mkf> --quick
```

52 assertions across every pipeline stage — detector configuration, SAA
reconstruction, detrending, all four algorithms, event and superevent
building, and the database schema. Prints PASS/FAIL per check and exits
non-zero on failure, so it can be used in a script.

Drop `--quick` to test all five timescales (~3 min instead of ~1 min). It
never runs EventHandler and writes to `test_polix.db`, so it is safe to run
repeatedly.

---

## Measuring sensitivity

```bash
python inject_recover.py --file <events.fits> --mkf <hk.mkf> \
    --n-runs 48 --n-injections 300 --jobs 8 --out injections.csv
```

Injects synthetic bursts of known duration and brightness into the real event
list at the **photon level**, runs the search blind, and measures what comes
back. About 8 minutes for 14,000 trials on 8 cores.

Reference result on the test observation:

| T90 | 50% complete | 90% complete |
|---|---|---|
| 0.05–0.3 s | 19 counts | 50 |
| 0.3–1.5 s | 52 | 94 |
| 1.5–8 s | 107 | 179 |
| 8–50 s | 299 | 538 |

The threshold scales as `T90^0.52`, the √T expected for background-limited
detection. Per-algorithm recovery:

```
SumThreshold 97.8%   Nsigma 94.3%   TopN 41.7%   Cumsum 15.0%
```

Output is one CSV row per injected burst, so the efficiency surface can be
re-plotted without re-running the search.

---

## Output

```
POLIX/
├── data/                             every observation's input files
│   ├── GaincorrUTevents<obs>.fits    event list
│   └── <obs>_HK_L0_V1p1.mkf          housekeeping, for SAA
└── results/                          = polix_output_dir
    ├── polix.db                      one database for the whole archive
    ├── POLIX_ranked_candidates.csv   written by the ranker
    └── <orbit>/                      one directory per observation
        ├── plots/                    per-algorithm diagnostic PDFs
        │   ├── Nsigma/               one per good window per timescale
        │   ├── TopN/
        │   ├── SumThreshold/
        │   └── Cumsum/
        ├── events/<candidate>/       spectrograms and light-curve PDFs
        ├── t90results/<candidate>/   duration fits
        └── lcs/                      FITS light curves, read back by T90
```

Adding an observation means dropping its event and housekeeping files into
`data/`; `bulk_run.py` discovers and pairs them, and skips the ones already
in the `orbits` table.

The `<orbit>` label is the integer part of the observation start time.

### The database

Four tables, with the same column names, types and keys as CIFT's, so the
same SQL works against a POLIX or a CZTI archive:

| Table | Contents |
|---|---|
| `orbits` | one row per observation: data path, good windows, settings |
| `polix_events` | one row per detection by one algorithm at one timescale |
| `superevents` | one row per candidate (grouped events) |
| `event_map` | which events belong to which candidate |
| `cumsum_cutoffs` | Cumsum's witness cutoffs (created by CIFT's Cumsum) |

Useful queries:

```sql
-- what has been processed
SELECT orbit, starttime, good_windows FROM orbits;

-- strongest candidates across the archive
SELECT super_eventid, num_events, coincidences, czt_t90
FROM superevents ORDER BY num_events DESC LIMIT 20;

-- which algorithms found a given candidate
SELECT e.algorithm, e.time_bin, e.triggertime
FROM polix_events e JOIN event_map m ON e.eventid = m.eventid
WHERE m.super_eventid = 'S36937135.51';
```

### Reading the results

- An **event** is one algorithm's detection at one timescale in one time bin.
- A **superevent** (candidate) is all events within
  `polix_superevent_group_time` of each other — one physical burst.

One burst produces many events, because four algorithms examine five
timescales and a burst covers many bins at fine binning. The *composition* of
a candidate is the evidence: a real burst is found by several independent
algorithms across several timescales, while background is usually caught by
one algorithm at one timescale.

Appendix D of `paper/polix_module_report.pdf` explains this in detail with
worked examples.

---

## Known issues

Three defects live in the **CIFT core**, which this port deliberately does not
modify. All have been referred to the CIFT authors. They are documented fully
in `paper/polix_module_report.pdf`.

**1. Reported significances are unreliable above ~1 s.**
`Lightcurve.get_stats` takes the peak from the detrended light curve but the
mean and dispersion from the raw rate, so the value grows as √Δt regardless of
signal. Background reaches 38 at 16.384 s while the strongest real candidate
reaches 23.5. **Detection is unaffected** — this only touches the reported
significance, and through it the ranker's top class.

**2. Some candidates carry a blank status.**
When a candidate contains no burst, the duration fit can raise instead of
returning null. The pipeline catches it and continues, but that candidate
never reaches the code that records its outcome. When counting candidates
without a measured T90, count both blank and *Not detected*.

**3. POLIX's energy band is selected through a Veto setting.**
`SuperEvent` chooses between `czt_eband` and `veto_eband` with a two-branch
conditional; POLIX falls through to `veto_eband`, which happens to equal
POLIX's only valid band index. Changing `veto_eband` for CZTI reasons would
break POLIX with a `KeyError`. The data used is correct — T90 is computed on
8–30 keV photons — but `polix_eband` is currently unread.

Two POLIX-side caveats:

- **Detector 3 has a residual ~12–14% gain offset**, so the fixed PHA window
  selects roughly 9–34 keV on it rather than 8–30 keV. Second-order for
  detection, since each detector is thresholded against its own statistics.
- **Cumsum is stateful.** Its witness cutoffs persist in `cumsum_cutoffs`
  between runs, so a re-run is not bit-identical until the table has
  stabilised. Delete `polix.db` for a reproducible run from scratch.

---

## Files

| File | Role |
|---|---|
| `polix_trigger.py` | entry point — searches one observation |
| `bulk_run.py` | entry point — searches many, in parallel, resumable |
| `POLIXCandidateRanker.py` | entry point — scores and ranks candidates |
| `test_pipeline.py` | entry point — 52 assertions across the pipeline |
| `inject_recover.py` | entry point — measures detection efficiency |
| `POLIXOrbit.py` | reads POLIX data, reconstructs good windows, writes the database |
| `POLIXDetector.py` | the four-detector definition and spectrograms |
| `POLIXSumThreshold.py` | SumThreshold with a live-bin MAD estimator |

Everything else — the light curve model, the search loop, `Nsigma`, `TopN`,
`Cumsum`, `SuperEvent`, `T90`, `EventHandler` — is CIFT's, used unchanged.

---

## Documentation

| Document | Contents |
|---|---|
| `POLIX_pipeline_walkthrough.ipynb` | guided notebook, stage by stage with plots |
| `paper/polix_module_report.pdf` | why each POLIX module exists; CIFT defects in detail |
| `paper/polix_cift.tex` | the paper draft |

## Reference

Sharma, Y., Marathe, A., Bhalerao, V., et al. 2021, *The Search for Fast
Transients with CZTI*, J. Astrophys. Astr., 42, 73
