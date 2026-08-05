# polix/inject_recover.py

"""
Injection-recovery study for the POLIX blind transient search.

Synthetic bursts of known duration and brightness are added to the real
POLIX event list, the search is run blind, and the fraction recovered is
measured as a function of burst properties. The result is the pipeline's
detection efficiency -- the limiting peak count rate at which a burst of a
given duration is found.

METHOD
------

Injection is at the PHOTON level, not the light-curve level. Each synthetic
burst contributes real event rows (time, detector, PHA) to the event list,
so the injected signal passes through the entire chain: the energy cut,
per-detector binning, gap masking, detrending, all four algorithms, the
coincidence requirement and superevent grouping. Injecting counts into
binned light curves instead would bypass the energy selection and the
detector-splitting logic, which are exactly the parts worth validating.

The hook is POLIXOrbit.load_events(), which is cached and used by
everything downstream. InjectedOrbit overrides it to return the real
photons plus the synthetic ones, so no change to POLIXOrbit is needed.

Burst profiles are Norris FRED (fast rise, exponential decay), sampled by
numerical inverse-CDF. The profile is scaled so that the interval between
the 5% and 95% points of its cumulative distribution equals the requested
duration -- i.e. the INJECTED T90 is genuinely the T90 of the profile,
which makes recovered-vs-injected duration a meaningful comparison.

Photon energies are drawn from the observed in-band PHA distribution.
There is no XPoSat mass model, so injected brightness cannot be expressed
as a physical fluence; amplitudes are quoted in counts and peak count
rate, as CIFT quotes its cutoff rates.

EFFICIENCY
----------

Many bursts are injected per pipeline run, spaced far enough apart that
they cannot interfere -- the binding constraint is the 100 s detrending
filter, so a minimum separation of 200 s is comfortable. One run therefore
yields several hundred independent trials. Runs are distributed over
worker processes, each in its own working directory so that their light
curve files and Cumsum databases do not collide.

Detection efficiency is scored on SUPEREVENTS, not on candidate-ranker
classes: the ranker's significance input is unreliable above ~1 s (see
Lightcurve.get_stats), whereas detection itself goes through the peak maps
and the coincidence requirement, which are unaffected.

USAGE
-----
    python inject_recover.py --file <events.fits> --mkf <hk.mkf> \
        --n-runs 36 --n-injections 300 --jobs 6 --out injections.csv

    # quick check that everything works, ~3 min
    python inject_recover.py --file ... --mkf ... --quick

Output is one CSV row per injected burst, so the efficiency surface can be
re-plotted without re-running the search.
"""

import os
import sys
import time
import shutil
import argparse
import logging
import tempfile
import multiprocessing as mp

BASE_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..")
)

sys.path.append(BASE_DIR)

import numpy as np

from Algorithms.Nsigma import Nsigma
from Algorithms.TopN import TopN
from Algorithms.Cumsum import Cumsum
from polix.POLIXSumThreshold import SumThreshold
from polix.POLIXOrbit import POLIXOrbit


# =====================================================
# BURST PROFILE
# =====================================================

def fred_sampler(t90, rng, n, ngrid=4096):
    """
    Sample photon arrival times from a Norris FRED profile.

    The profile is
        I(t) = exp(-tau1 / t - t / tau2),   t > 0
    with a fixed rise-to-decay ratio. It is evaluated on a grid, converted
    to a normalised CDF, and scaled so that the 5%-95% interval of that CDF
    equals `t90`. Arrival times are then drawn by inverse-CDF sampling.

    Args:
        t90 (float): desired duration in seconds
        rng (np.random.Generator): random generator
        n (int): number of photons to draw
        ngrid (int): resolution of the CDF grid

    Returns:
        tuple[np.ndarray, float, float]:
            arrival times relative to the burst 5% point,
            the peak of the normalised profile (per second),
            the full 0-100% extent of the profile in seconds
    """

    # Fixed shape: tau1 sets the rise, tau2 the decay. The ratio controls
    # asymmetry; these values give a recognisably GRB-like pulse.
    tau1, tau2 = 0.2, 1.0

    tgrid = np.linspace(1e-4, 20.0, ngrid)

    prof = np.exp(-tau1 / tgrid - tgrid / tau2)

    cdf = np.cumsum(prof)
    cdf /= cdf[-1]

    # Scale time so that t95 - t05 equals the requested duration
    t05 = np.interp(0.05, cdf, tgrid)
    t95 = np.interp(0.95, cdf, tgrid)

    scale = t90 / (t95 - t05)

    tgrid_s = tgrid * scale

    times = np.interp(rng.random(n), cdf, tgrid_s) - t05 * scale

    # Peak instantaneous rate, as a fraction of total counts per second
    dt = np.diff(tgrid_s)
    dens = prof[:-1] / np.sum(prof[:-1] * dt)
    peak_frac = float(np.max(dens))

    return times, peak_frac, float(tgrid_s[-1])


def make_burst(t0, t90, n_counts, rng, pha_pool, det_probs):
    """
    Build the synthetic event rows for one burst.

    Args:
        t0 (float): time of the burst 5% point, in mission seconds
        t90 (float): duration in seconds
        n_counts (int): total counts summed over the four detectors
        rng (np.random.Generator): random generator
        pha_pool (np.ndarray): observed in-band PHA values to draw from
        det_probs (np.ndarray): per-detector probabilities, length 4

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray, float]:
            times, detectors, PHA values, and the peak rate in counts/s
    """

    offsets, peak_frac, _ = fred_sampler(t90, rng, n_counts)

    times = t0 + offsets

    dets = rng.choice(4, size=n_counts, p=det_probs).astype(np.uint8)

    phas = rng.choice(pha_pool, size=n_counts).astype(np.int16)

    peak_rate = peak_frac * n_counts

    return times, dets, phas, peak_rate


# =====================================================
# ORBIT WITH INJECTED PHOTONS
# =====================================================

class InjectedOrbit(POLIXOrbit):
    """
    POLIXOrbit whose event list carries synthetic bursts.

    Only load_events() is overridden. Because POLIXOrbit caches the result
    and every downstream step reads through it, this is sufficient to make
    the whole pipeline see the injected photons.
    """

    def __init__(self, fits_file, config, mkf_file=None, injections=None):

        self._injections = injections if injections is not None else []

        super().__init__(fits_file, config, mkf_file=mkf_file)

    def load_events(self):

        if getattr(self, "_events", None) is None:

            base = super().load_events()

            if len(self._injections) == 0:
                return base

            t_add = np.concatenate([b[0] for b in self._injections])
            d_add = np.concatenate([b[1] for b in self._injections])
            p_add = np.concatenate([b[2] for b in self._injections])

            time = np.concatenate([base[0], t_add])
            det = np.concatenate([base[1], d_add])
            pha = np.concatenate([base[2], p_add])

            order = np.argsort(time)

            self._events = (time[order], det[order], pha[order])

        return self._events


# =====================================================
# ONE REALISATION
# =====================================================

def build_config(db_path):

    return {
        "filtertype": "median",
        "filterorder": 3,
        "filterwidth": 100,
        "bad_quad_frac_cutoff": 0.5,
        "bad_quad_dip_cutoff": 5,
        "Nsigma-N": 5,
        "TopN-N": 5,
        "db": db_path,
        "Cumsum-far": 1.0,
        "Cumsum-timespan": 4156.0,
        "Cumsum-orbit-window": 5,
        "SAA_buffer_time": 100.0,
        "split_min_time": 100.0,
        "superevent_group_time": 5,
    }


def search(orbit, logger):
    """
    Run the four algorithms and build superevents.

    Returns:
        list[dict]: superevent records with trigger time and the set of
        algorithm prefixes that contributed.
    """

    for Algo in (Nsigma, TopN, SumThreshold, Cumsum):
        Algo(orbit.config, logger).run(orbit, plot=False)

    events = orbit.events

    orbit.events = [
        {"eventid": e[0], "triggertime": e[1], "orbit": e[2],
         "time_bin": e[3], "timescale": e[3], "total_significance": e[4],
         "band_significances": e[5], "det_quads": e[6], "bad_quads": e[7],
         "peak_maps": e[8]}
        for e in events
    ]

    orbit.create_superevents()

    # Member events of each superevent, with their own trigger times and
    # time bins. Matching is done against these rather than against the
    # superevent's own trigger time: create_superevents labels a group with
    # group[0], the EARLIEST member trigger, and a 16.384 s bin centre can
    # sit ~8 s from the true burst time. A bright burst triggers at every
    # timescale, so its superevent label drifts to the coarse-bin centre,
    # while a faint burst triggers only at 0.064 s and is labelled
    # accurately. Matching on the label alone therefore rejects exactly the
    # brightest bursts.
    ev_lookup = {e["eventid"]: e for e in orbit.events}

    members = {}

    for eid, sid in orbit.event_map:
        if eid in ev_lookup:
            members.setdefault(sid, []).append(
                (ev_lookup[eid]["triggertime"],
                 ev_lookup[eid]["time_bin"],
                 eid[:2])
            )

    return [
        {
            "eventid": se[0],
            "triggertime": float(se[1]),
            "n_events": int(se[2]),
            "coinc": int(se[6]),
            "members": members.get(se[0], []),
        }
        for se in orbit.super_events
    ]


def place_injections(split_start, split_end, n, rng,
                     min_sep=200.0, edge=200.0):
    """
    Choose burst times inside good windows, respecting a minimum separation.

    Args:
        split_start (list[float]): good window start times
        split_end (list[float]): good window end times
        n (int): number of injections requested
        rng: random generator
        min_sep (float): minimum separation between bursts, in seconds.
            The binding constraint is the 100 s detrending filter; 200 s
            means no two bursts share filter support.
        edge (float): keep-out distance from the edges of a good window

    Returns:
        np.ndarray: burst times, possibly fewer than requested if the
        available good time cannot hold them.
    """

    slots = []

    for s, e in zip(split_start, split_end):

        lo, hi = s + edge, e - edge

        if hi - lo < min_sep:
            continue

        k = int((hi - lo) // min_sep)

        # Evenly spaced slots, jittered within their cell
        for i in range(k):
            cell_lo = lo + i * min_sep
            slots.append(cell_lo + rng.random() * min_sep * 0.5)

    slots = np.array(slots)

    rng.shuffle(slots)

    return np.sort(slots[:n])


def run_one(args):
    """
    One realisation: inject, search, match. Executed in a worker process.
    """

    (run_id, fits_file, mkf_file, n_inj, seed, t90_range, counts_range,
     workdir, baseline_times, split_start, split_end,
     pha_pool, det_probs) = args

    cwd0 = os.getcwd()

    os.makedirs(workdir, exist_ok=True)
    os.chdir(workdir)

    try:
        return _run_one_inner(
            run_id, fits_file, mkf_file, n_inj, seed, t90_range,
            counts_range, workdir, baseline_times, split_start,
            split_end, pha_pool, det_probs)
    finally:
        # Restore the caller's directory. Matters when jobs == 1, where
        # this executes in the parent process and leaving the cwd inside
        # the scratch tree would send the output CSV there -- to be
        # deleted with it.
        os.chdir(cwd0)


def _run_one_inner(run_id, fits_file, mkf_file, n_inj, seed, t90_range,
                   counts_range, workdir, baseline_times, split_start,
                   split_end, pha_pool, det_probs):

    logging.basicConfig(level=logging.ERROR)
    logger = logging.getLogger("POLIX")
    logger.setLevel(logging.ERROR)

    rng = np.random.default_rng(seed)

    config = build_config(os.path.join(workdir, "inj.db"))

    # The good windows and the PHA / detector distributions are properties
    # of the observation, measured once by the caller and passed in. Building
    # a probe orbit here just to rediscover them would double the cost of
    # every realisation.
    t0s = place_injections(split_start, split_end, n_inj, rng)

    t90s = np.exp(rng.uniform(*np.log(t90_range), size=len(t0s)))
    counts = np.exp(rng.uniform(*np.log(counts_range), size=len(t0s)))
    counts = np.maximum(counts.astype(int), 1)

    bursts = []
    peak_rates = []

    for t0, t90, nc in zip(t0s, t90s, counts):
        tt, dd, pp, pr = make_burst(t0, t90, int(nc), rng, pha_pool, det_probs)
        bursts.append((tt, dd, pp))
        peak_rates.append(pr)

    # ---- run the search on the injected data ----
    orbit = InjectedOrbit(fits_file, config, mkf_file=mkf_file,
                          injections=bursts)
    orbit.detrend_lcs()

    supers = search(orbit, logger)

    # Superevents that also appear in the un-injected baseline are real
    # candidates, not recoveries, and are excluded from matching.
    base = np.array(baseline_times) if len(baseline_times) else np.array([])

    rows = []

    for t0, t90, nc, pr in zip(t0s, t90s, counts, peak_rates):

        best = None        # (|dt|, superevent, matched algos, finest tbin)

        for se in supers:

            # A superevent that coincides with a real candidate from the
            # un-injected baseline is not a recovery.
            if base.size and np.min(
                    np.abs(base - se["triggertime"])) < 5.0:
                continue

            hits = []

            for t_ev, tbin_ev, algo in se["members"]:

                # An event reports its bin centre, so the burst peak lies
                # within +/- tbin/2 of it; different algorithms may trigger
                # on different parts of the burst, hence the +T90; plus a
                # small floor.
                tol = 0.5 * tbin_ev + t90 + 0.5

                if abs(t_ev - t0) <= tol:
                    hits.append((abs(t_ev - t0), tbin_ev, algo))

            if not hits:
                continue

            dmin = min(h[0] for h in hits)

            if best is None or dmin < best[0]:
                best = (dmin, se,
                        sorted({h[2] for h in hits}),
                        min(h[1] for h in hits))

        rows.append({
            "run": run_id,
            "t0": t0,
            "t90_inj": t90,
            "counts_inj": int(nc),
            "peak_rate_inj": pr,
            "recovered": best is not None,
            "dt": best[0] if best else np.nan,
            "n_events": best[1]["n_events"] if best else 0,
            "coinc": best[1]["coinc"] if best else 0,
            "algos": "|".join(best[2]) if best else "",
            "n_algos": len(best[2]) if best else 0,
            "best_tbin": best[3] if best else np.nan,
        })

    return rows


# =====================================================
# MAIN
# =====================================================

def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--file", required=True)
    parser.add_argument("--mkf", default=None)
    parser.add_argument("--n-runs", type=int, default=36,
                        help="pipeline realisations (default 36)")
    parser.add_argument("--n-injections", type=int, default=300,
                        help="bursts per realisation (default 300)")
    parser.add_argument("--jobs", type=int, default=6,
                        help="worker processes (default 6)")
    parser.add_argument("--t90-min", type=float, default=0.05)
    parser.add_argument("--t90-max", type=float, default=50.0)
    parser.add_argument("--counts-min", type=float, default=30.0)
    parser.add_argument("--counts-max", type=float, default=3000.0)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--out", default="injections.csv")
    parser.add_argument("--quick", action="store_true",
                        help="1 run of 50 injections, for a smoke test")
    args = parser.parse_args()

    if args.quick:
        args.n_runs, args.n_injections, args.jobs = 1, 50, 1

    # Resolve the output path BEFORE anything changes directory, so the CSV
    # cannot land inside the scratch tree that is deleted at the end.
    out = os.path.abspath(args.out)

    logging.basicConfig(level=logging.ERROR)
    logger = logging.getLogger("POLIX")
    logger.setLevel(logging.ERROR)

    scratch = tempfile.mkdtemp(prefix="polix_inj_")

    print(f"\nScratch: {scratch}")

    # =================================================
    # BASELINE: the real candidates, with no injections
    # =================================================

    print("\nBaseline search (no injections)...")

    t_ref = time.time()

    base_dir = os.path.join(scratch, "baseline")
    os.makedirs(base_dir, exist_ok=True)

    cwd0 = os.getcwd()
    os.chdir(base_dir)

    config = build_config(os.path.join(base_dir, "base.db"))

    orbit = POLIXOrbit(args.file, config, mkf_file=args.mkf)
    orbit.detrend_lcs()

    baseline = search(orbit, logger)
    baseline_times = [se["triggertime"] for se in baseline]

    # Observation properties the workers need, measured once here rather
    # than rediscovered per realisation.
    split_start = list(orbit.split_start)
    split_end = list(orbit.split_end)

    _, d_real, p_real = orbit.load_events()

    in_band = (p_real >= 554) & (p_real <= 2077)

    rng0 = np.random.default_rng(args.seed)

    pool = p_real[in_band]
    pha_pool = rng0.choice(pool, size=min(200000, pool.size))

    det_probs = np.bincount(d_real[in_band], minlength=4).astype(float)
    det_probs /= det_probs.sum()

    os.chdir(cwd0)

    per_run = time.time() - t_ref

    print(f"  {len(baseline_times)} real candidates, {per_run:.0f} s per run")
    print(f"  detector fractions: "
          + ", ".join(f"{p:.3f}" for p in det_probs))
    print(f"  {args.n_runs} runs / {args.jobs} jobs "
          f"-> approx {per_run * args.n_runs / args.jobs / 60:.0f} min")

    del orbit

    # =================================================
    # INJECTION RUNS
    # =================================================

    print(f"\nInjecting {args.n_injections} bursts x {args.n_runs} runs "
          f"on {args.jobs} workers...")

    jobs = [
        (i, args.file, args.mkf, args.n_injections, args.seed + 1000 * i,
         (args.t90_min, args.t90_max),
         (args.counts_min, args.counts_max),
         os.path.join(scratch, f"w{i % args.jobs}_r{i}"), baseline_times,
         split_start, split_end, pha_pool, det_probs)
        for i in range(args.n_runs)
    ]

    t_ref = time.time()

    if args.jobs == 1:
        results = [run_one(j) for j in jobs]
    else:
        ctx = mp.get_context("spawn")
        with ctx.Pool(args.jobs) as pool:
            results = pool.map(run_one, jobs)

    rows = [r for rs in results for r in rs]

    print(f"  {len(rows)} trials in {(time.time() - t_ref) / 60:.1f} min")

    # =================================================
    # OUTPUT
    # =================================================

    import pandas as pd

    df = pd.DataFrame(rows)

    df.to_csv(out, index=False)

    print(f"\nWrote {out}")

    # ---- summary ----
    t90_edges = np.array([0.05, 0.3, 1.5, 8.0, 50.0])
    c_edges = np.array([30, 100, 300, 1000, 3000])

    print("\n" + "=" * 66)
    print("  RECOVERY FRACTION      (recovered / trials)")
    print("=" * 66)

    header = "  t90 (s)       " + "".join(
        f"{c_edges[i]:>5.0f}-{c_edges[i+1]:<8.0f}"
        for i in range(len(c_edges) - 1)
    )
    print(header)

    for i in range(len(t90_edges) - 1):

        m = (df.t90_inj >= t90_edges[i]) & (df.t90_inj < t90_edges[i + 1])

        line = f"  {t90_edges[i]:>5.2f}-{t90_edges[i+1]:<8.1f}"

        for j in range(len(c_edges) - 1):
            mm = m & (df.counts_inj >= c_edges[j]) & \
                 (df.counts_inj < c_edges[j + 1])
            if mm.sum():
                frac = 100 * df.recovered[mm].mean()
                line += f"{frac:>4.0f}% {df.recovered[mm].sum():>4}/{mm.sum():<5}"
            else:
                line += f"{'--':>14}"

        print(line)

    print("\n  Recovery must increase with brightness along each row.")
    print("  Cells with few trials will violate that through noise alone;")
    print("  check the counts before reading anything into a reversal.")

    print("\n  overall recovery: "
          f"{100 * df.recovered.mean():.1f}% of {len(df)} trials")

    rec = df[df.recovered]

    if len(rec):
        print("\n  algorithm contribution among recovered bursts:")
        for a, name in [("EN", "Nsigma"), ("ET", "TopN"),
                        ("ES", "SumThreshold"), ("EC", "Cumsum")]:
            f = rec.algos.str.contains(a).mean()
            print(f"    {name:<14} {100 * f:5.1f}%")

    shutil.rmtree(scratch, ignore_errors=True)

    return 0


if __name__ == "__main__":
    sys.exit(main())
