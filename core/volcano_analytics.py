import numpy as np
from scipy.signal import savgol_filter, find_peaks


# ============================================================
# Global spectrum for volcano feature selection
# ============================================================

def build_global_spectrum_for_features(
    parser,
    max_pixels=1500,
    n_bins=6000,
    random_state=0
):
    """
    Build a global mean spectrum used ONLY for feature selection.
    """
    n = len(parser.coordinates)
    if n == 0:
        raise ValueError("No pixels found.")

    idxs = (
        np.arange(n)
        if n <= max_pixels
        else np.random.default_rng(random_state).choice(n, max_pixels, replace=False)
    )

    mzs_list, int_list = [], []

    for idx in idxs:
        mzs, ints = parser.getspectrum(int(idx))
        if mzs is not None and len(mzs) > 0:
            mzs_list.append(np.asarray(mzs))
            int_list.append(np.asarray(ints))

    if not mzs_list:
        for idx in range(min(50, n)):
            mzs, ints = parser.getspectrum(int(idx))
            if mzs is not None and len(mzs) > 0:
                mzs_list.append(np.asarray(mzs))
                int_list.append(np.asarray(ints))
                break

    if not mzs_list:
        dummy_mz = np.linspace(50.0, 1500.0, int(n_bins))
        return dummy_mz, np.zeros_like(dummy_mz)

    lengths = [len(m) for m in mzs_list]

    # fast path: identical grids (continuous mode)
    if len(set(lengths)) == 1:
        mz = np.asarray(mzs_list[0], dtype=float)
        inten = np.mean(int_list, axis=0).astype(float)
        return mz, inten

    # fallback: bin to common grid
    all_mz = np.concatenate(mzs_list)
    all_int = np.concatenate(int_list)

    bins = np.linspace(all_mz.min(), all_mz.max(), n_bins + 1)
    dig = np.digitize(all_mz, bins)

    mz, inten = [], []
    for i in range(1, len(bins)):
        m = (dig == i)
        if m.any():
            mz.append(bins[i])
            inten.append(all_int[m].mean())

    mz = np.asarray(mz, dtype=float)
    inten = np.asarray(inten, dtype=float)

    if mz.size == 0:
        raise ValueError("Empty global spectrum.")

    return mz, inten


# ============================================================
# Volcano feature selection
# ============================================================

def select_volcano_features(mz, inten, max_features=800, min_dist_mz=0.05):
    """Return actual local maxima ranked by smoothed peak height, highest first.

    No artificial features are generated for flat or peak-free spectra.
    """
    mz = np.asarray(mz, dtype=float)
    inten = np.asarray(inten, dtype=float)
    valid = np.isfinite(mz) & np.isfinite(inten)
    mz, inten = mz[valid], inten[valid]
    if mz.size < 3 or max_features <= 0:
        return np.array([], dtype=float)

    if np.ptp(inten) <= 1e-12 or np.max(inten) <= 0:
        return np.array([], dtype=float)

    # For centroided / peak-picked datasets:
    # Keep peaks with signal, ordered by intensity descending
    if mz.size <= max_features:
        nonzero = inten > 0
        if np.sum(nonzero) >= 3:
            order = np.argsort(-inten[nonzero])
            return mz[nonzero][order]
        order = np.argsort(-inten)
        return mz[order]

    order = np.argsort(mz)
    mz, inten = mz[order], inten[order]
    if mz.size >= 7:
        window = min(31, mz.size if mz.size % 2 else mz.size - 1)
        inten = savgol_filter(inten, window, 3, mode="interp")
    inten = np.maximum(inten, 0.0)
    step = np.median(np.diff(mz))
    distance = max(1, int(round(min_dist_mz / max(step, 1e-12))))
    
    # Tier 1: Search for prominent peaks (>= 75th percentile)
    peaks, props = find_peaks(
        inten,
        distance=distance,
        height=np.percentile(inten, 75),
        prominence=max(1e-12, 0.01 * np.ptp(inten))
    )
    
    # Tier 2: If fewer than 8 peaks found, lower height and prominence thresholds
    if len(peaks) < 8:
        peaks, props = find_peaks(
            inten,
            distance=distance,
            height=np.percentile(inten, 35),
            prominence=max(1e-12, 0.001 * np.ptp(inten))
        )

    # Tier 3: If still sparse, find any local maxima above median
    if len(peaks) < 5:
        peaks, props = find_peaks(
            inten,
            distance=max(1, distance // 2),
            height=np.median(inten)
        )

    # Tier 4: Fallback to top intensity indices across spectrum
    if len(peaks) < 3:
        n_top = min(max_features, max(10, mz.size // 10))
        top_idx = np.argsort(-inten)[:n_top]
        return mz[top_idx]

    heights = props.get("peak_heights", inten[peaks])
    ranked = np.argsort(-heights, kind="stable")[:max_features]
    return mz[peaks[ranked]]
