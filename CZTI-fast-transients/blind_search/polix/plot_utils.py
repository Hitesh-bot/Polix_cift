import numpy as np
import matplotlib.pyplot as plt
import os

from polix_utils import load_polix_events, apply_energy_cut


def plot_lightcurve_around_event(filename, t0, window=5, save_dir="plots"):

    os.makedirs(save_dir, exist_ok=True)

    # -------------------------
    # LOAD DATA
    # -------------------------
    time, det, pha = load_polix_events(filename)
    time, det = apply_energy_cut(time, det, pha)

    # -------------------------
    # WINDOW CUT
    # -------------------------
    mask = (time > t0 - window) & (time < t0 + window)
    time = time[mask]
    det = det[mask]

    # -------------------------
    # LIGHTCURVE
    # -------------------------
    bin_size = 0.1
    bins = np.arange(time.min(), time.max(), bin_size)
    t = 0.5 * (bins[:-1] + bins[1:])

    rates = []
    for d in range(4):
        counts, _ = np.histogram(time[det == d], bins=bins)
        rates.append(counts / bin_size)

    rates = np.array(rates)
    total = rates.sum(axis=0)

    # -------------------------
    # FIGURE
    # -------------------------
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(10, 8),
        gridspec_kw={"height_ratios": [2, 1]},
        sharex=True
    )

    # -------------------------
    # LIGHTCURVE
    # -------------------------
    ax1.plot(t, total, color="black", lw=2)
    ax1.axvline(t0, color="red", linestyle="--", lw=2)

    ax1.set_ylabel("Rate")
    ax1.set_title(f"Event @ {t0:.2f}")
    ax1.grid(alpha=0.3)

    # -------------------------
    # WATERFALL
    # -------------------------
    timescales = np.logspace(-1, 1, 25)

    power_map = []

    bg_mask = (t < t0 - 2) | (t > t0 + 2)
    bkg_rate = np.median(total[bg_mask]) if np.any(bg_mask) else np.median(total)

    N = len(total)

    for ts in timescales:

        k = max(int(ts / bin_size), 1)
        counts = np.convolve(total, np.ones(k), mode='same')

        mu = bkg_rate * k
        sig = (counts - mu) / np.sqrt(mu + 1e-6)
        sig = np.clip(sig, 0, None)

        if len(sig) != N:
            sig = np.pad(sig[:N], (0, max(0, N - len(sig))))

        power_map.append(sig)

    power_map = np.vstack(power_map)
    power_map = np.log1p(power_map)

    vmax = np.percentile(power_map, 99)

    im = ax2.imshow(
        power_map,
        aspect='auto',
        extent=[t.min(), t.max(), timescales.min(), timescales.max()],
        origin='lower',
        cmap="Blues",
        vmin=0,
        vmax=vmax
    )

    ax2.set_yscale('log')
    ax2.axvline(t0, color='red', linestyle='--', lw=2)

    ax2.set_ylabel("Timescale (s)")
    ax2.set_xlabel("Time (s)")

    plt.colorbar(im, ax=ax2, label="Log Significance")

    # -------------------------
    # SAVE
    # -------------------------
    save_path = os.path.join(save_dir, f"event_{int(t0)}.png")
    plt.tight_layout()
    plt.savefig(save_path, dpi=150)

    print(f"Saved → {save_path}")
    plt.close()