# polix/t90_polix.py

import numpy as np
import matplotlib.pyplot as plt
import os


# -------------------------
# BACKGROUND FIT (QUADRATIC)
# -------------------------
def fit_background(time, counts, t0, exclude=2.0):
    """
    Fit quadratic background excluding burst region.
    """

    # exclude burst region
    mask = (time < t0 - exclude) | (time > t0 + exclude)

    if np.sum(mask) < 10:
        # fallback: flat background
        return np.full_like(counts, np.median(counts))

    t_bg = time[mask]
    c_bg = counts[mask]

    # quadratic fit
    coeffs = np.polyfit(t_bg, c_bg, 2)

    bkg = np.polyval(coeffs, time)

    return bkg


# -------------------------
# COMPUTE T90 (CIFT STYLE)
# -------------------------
def compute_t90_advanced(time, counts, t0):
    """
    Full CIFT-style T90:
    - background subtraction
    - cumulative
    """

    time = np.asarray(time)
    counts = np.asarray(counts)

    # -------------------------
    # BACKGROUND
    # -------------------------
    bkg = fit_background(time, counts, t0)

    # subtract background
    signal = counts - bkg

    # remove negative fluctuations
    signal = np.clip(signal, 0, None)

    total_counts = np.sum(signal)

    if total_counts <= 0:
        return np.nan, None, None, None, bkg, signal

    # cumulative
    cumsum = np.cumsum(signal)
    cumsum_norm = cumsum / total_counts

    # interpolate
    t05 = np.interp(0.05, cumsum_norm, time)
    t95 = np.interp(0.95, cumsum_norm, time)

    t90 = t95 - t05

    return t90, t05, t95, cumsum_norm, bkg, signal


# -------------------------
# MONTE CARLO UNCERTAINTY
# -------------------------
def estimate_t90_uncertainty(time, counts, t0, n_iter=100):
    """
    Poisson sampling for uncertainty
    """

    t90_samples = []

    for _ in range(n_iter):

        noisy = np.random.poisson(np.clip(counts, 0, None))

        t90, *_ = compute_t90_advanced(time, noisy, t0)

        if not np.isnan(t90):
            t90_samples.append(t90)

    if len(t90_samples) == 0:
        return np.nan

    return np.std(t90_samples)


# -------------------------
# PLOT
# -------------------------
def plot_t90(time, counts, t0, save_dir="plots"):

    os.makedirs(save_dir, exist_ok=True)

    t90, t05, t95, cumsum_norm, bkg, signal = compute_t90_advanced(time, counts, t0)

    if np.isnan(t90):
        print("T90 failed")
        return

    t90_err = estimate_t90_uncertainty(time, counts, t0)

    fig, axs = plt.subplots(4, 1, figsize=(10, 12), sharex=True)

    # -------------------------
    # RAW + BACKGROUND
    # -------------------------
    axs[0].plot(time, counts, color='black', label='Raw')
    axs[0].plot(time, bkg, color='red', linestyle='--', label='Background')
    axs[0].axvline(t0, color='blue', linestyle='--')
    axs[0].set_ylabel("Counts")
    axs[0].legend()
    axs[0].set_title(f"T90 = {t90:.2f} ± {t90_err:.2f} s")

    # -------------------------
    # SIGNAL
    # -------------------------
    axs[1].plot(time, signal, color='green')
    axs[1].set_ylabel("Signal")

    # -------------------------
    # CUMULATIVE
    # -------------------------
    axs[2].plot(time, cumsum_norm, color='blue')
    axs[2].axhline(0.05, linestyle='--')
    axs[2].axhline(0.95, linestyle='--')
    axs[2].axvline(t05, color='green')
    axs[2].axvline(t95, color='red')
    axs[2].set_ylabel("Cumulative")

    # -------------------------
    # FINAL LC
    # -------------------------
    axs[3].plot(time, counts, color='black')
    axs[3].axvspan(t05, t95, color='orange', alpha=0.3)
    axs[3].set_xlabel("Time (s)")
    axs[3].set_ylabel("Counts")

    save_path = os.path.join(save_dir, f"t90_{int(t0)}.png")

    plt.tight_layout()
    plt.savefig(save_path, dpi=150)
    plt.close()

    print(f"Saved → {save_path}")