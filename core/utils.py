"""Spatial array synthesis, coordinate mapping, and numerical validation for PyMSIViz.

100% native implementation designed specifically for high-speed spectral slicing
and continuous/processed mass spectrometry imaging datasets.

Author: Betül Karabudak
License: MIT
"""

from __future__ import annotations
import numpy as np
from typing import Tuple, Optional, Callable


def locate_mz_indices(
    mz_vector: np.ndarray,
    target_mz: float,
    tolerance: float = 0.5,
    tol: Optional[float] = None
) -> Tuple[int, int]:
    """Find the inclusive start and end index range for target_mz +/- tolerance.
    
    Uses binary search on sorted m/z array via np.searchsorted.
    Returns (start, end) where start <= end if peaks are present within the window,
    or (1, 0) if no peak lies within the tolerance window.
    """
    if tol is not None:
        tolerance = tol
    if mz_vector is None or len(mz_vector) == 0:
        return 1, 0

    lower_bound = target_mz - tolerance
    upper_bound = target_mz + tolerance

    start_idx = int(np.searchsorted(mz_vector, lower_bound, side="left"))
    end_idx = int(np.searchsorted(mz_vector, upper_bound, side="right")) - 1

    return start_idx, end_idx


def compute_ion_slice_matrix(
    parser,
    target_mz: float,
    tolerance: float,
    z_plane: int = 1,
    reduce_func=sum,
    *,
    cancel_cb: Optional[Callable[[], bool]] = None,
    progress_cb: Optional[Callable[[int], None]] = None
) -> Optional[np.ndarray]:
    """Synthesize a 2D spatial distribution map (ion image) from MSI spectra.
    
    Iterates spatial pixel coordinates for the specified z-plane, extracts
    intensity within [target_mz - tolerance, target_mz + tolerance], and projects
    into a calibrated 2D matrix (height x width).
    """
    tol = abs(float(tolerance))
    t_mz = float(target_mz)
    target_z = int(z_plane)

    dim_y = int(parser.imzmldict["max count of pixels y"])
    dim_x = int(parser.imzmldict["max count of pixels x"])
    heatmap = np.zeros((dim_y, dim_x), dtype=np.float64)

    coords = parser.coordinates
    total_pixels = len(coords)
    if total_pixels == 0:
        return heatmap

    progress_interval = max(1, total_pixels // 100)

    # Continuous mode optimization: shared m/z grid across all pixels
    is_continuous = bool(getattr(parser, "imzmldict", {}).get("continuous", False))
    fixed_range = None
    if is_continuous and total_pixels > 0:
        ref_mz, _ = parser.getspectrum(0)
        if ref_mz is not None and len(ref_mz) > 0:
            fixed_range = locate_mz_indices(ref_mz, t_mz, tol)

    for pixel_idx, (px_x, px_y, px_z) in enumerate(coords):
        if cancel_cb and cancel_cb():
            return None

        if px_z == target_z:
            mzs, intensities = parser.getspectrum(pixel_idx)
            if fixed_range is not None:
                start_i, end_i = fixed_range
            else:
                start_i, end_i = locate_mz_indices(mzs, t_mz, tol)

            if start_i <= end_i and len(intensities) > end_i:
                peak_window = intensities[start_i : end_i + 1]
                if len(peak_window) > 0:
                    grid_y = px_y - 1
                    grid_x = px_x - 1
                    if 0 <= grid_y < dim_y and 0 <= grid_x < dim_x:
                        heatmap[grid_y, grid_x] = reduce_func(peak_window)

        if progress_cb and (pixel_idx % progress_interval == 0):
            progress_cb(int((pixel_idx / total_pixels) * 100))

    if progress_cb:
        progress_cb(100)

    return heatmap


# Aliases for compatibility
getionimage = compute_ion_slice_matrix
bisect_spectrum = locate_mz_indices


def crop_zero_rows_cols(image):
    """
    Crop all-zero rows/cols but also return mapping indices (for ROI back-mapping).
    Returns: cropped, row_idx, col_idx
    """
    if image.size == 0:
        return image, np.array([], dtype=int), np.array([], dtype=int)

    row_mask = ~(image == 0).all(axis=1)
    col_mask = ~(image == 0).all(axis=0)

    row_idx = np.where(row_mask)[0]
    col_idx = np.where(col_mask)[0]

    if row_idx.size == 0 or col_idx.size == 0:
        return image, np.arange(image.shape[0]), np.arange(image.shape[1])

    cropped = image[np.ix_(row_idx, col_idx)]
    return cropped, row_idx, col_idx


def validate_numeric_input(value_str, param_name, allow_zero=False):
    try:
        value = float(value_str)
        if not allow_zero and value <= 0:
            raise ValueError(f"{param_name} must be positive")
        return value
    except Exception:
        raise ValueError(f"Invalid {param_name}: {value_str}")


def extract_sample_context(imzml_path: str) -> dict:
    """Extract sample origin, tissue category, polarity, and known markers from imzML header.
    
    Reads XML header metadata directly without loading the entire binary file.
    """
    import os
    import re

    header_text = ""
    try:
        with open(imzml_path, "r", errors="ignore") as f:
            for _ in range(120):
                line = f.readline()
                if not line:
                    break
                header_text += line
                if "<run " in line or "<spectrumList " in line:
                    break
    except Exception:
        pass

    sources = re.findall(r'<sourceFile\s+[^>]*name=\"([^\"]*)\"[^>]*location=\"([^\"]*)\"', header_text)
    if not sources:
        sources = re.findall(r'<sourceFile\s+[^>]*location=\"([^\"]*)\"[^>]*name=\"([^\"]*)\"', header_text)
        sources = [(b, a) for a, b in sources]

    source_name = sources[0][0] if sources else ""
    source_loc = sources[0][1] if sources else ""

    modality = "MALDI"
    h_low = header_text.lower()
    p_low = imzml_path.lower()
    if "matrix-assisted" in h_low:
        modality = "MALDI-TOF"
    elif "desorption electrospray" in h_low or "desi" in p_low:
        modality = "DESI-MS"
    elif "laser ablation" in h_low or "la-esi" in p_low:
        modality = "LA-ESI-MS"
    elif "low temperature plasma" in h_low or "ltp" in p_low:
        modality = "LTP-MS"
    elif "electrospray" in h_low:
        modality = "ESI-MS"

    polarity = "Positive (+)"
    if "negative scan" in h_low or "180817_neg" in p_low or "neg" in p_low:
        polarity = "Negative (-)"

    full_str = (imzml_path + " " + source_name + " " + source_loc).lower()

    if re.search(r'\b(au_gsh|au-gsh|gold[_-]?gsh|au_standard)\b', full_str) or re.search(r'(^|[\/\\])au(\.imzml|[\/\\]|$)', full_str):
        return {
            "sample_name": "Gold-Glutathione Standard (Au-GSH)",
            "tissue_type": "Calibration Standard / Nanoclusters",
            "organism": "Inorganic / Nanomaterial Standard",
            "source_origin": source_loc or source_name or "Au_GSH Calibration Standard",
            "modality": modality,
            "polarity": polarity,
            "expected_classes": "Au Clusters (Au1+, Au2+, Au3+), Au-GSH Complexes, Matrix Adducts",
            "markers": {
                196.967: {"name": "Au1+ (Elemental Gold Ion)", "formula": "Au", "adduct": "[M]+", "theor_mz": 196.9666, "class": "Gold Calibration Ion"},
                393.933: {"name": "Au2+ (Di-Gold Cluster)", "formula": "Au2", "adduct": "[M]+", "theor_mz": 393.9331, "class": "Di-Gold Cluster"},
                567.280: {"name": "Au-GSH Cluster Base Peak", "formula": "[Au+GSH+Na]+", "adduct": "[M+Na]+", "theor_mz": 567.2800, "class": "Gold-Glutathione Complex"},
                590.900: {"name": "Au3+ (Tri-Gold Cluster)", "formula": "Au3", "adduct": "[M]+", "theor_mz": 590.8997, "class": "Tri-Gold Cluster"},
            },
        }
    elif any(k in full_str for k in ["lens", "bfsp", "bovin", "eye"]):
        return {
            "sample_name": "Bovine Eye Lens (BFSP Structural Protein)",
            "tissue_type": "Ocular Tissue (Eye Lens)",
            "organism": "Bos taurus (Bovine)",
            "source_origin": source_name or "BFSP Bovine Eye Lens Dataset",
            "modality": modality,
            "polarity": polarity,
            "expected_classes": "Membrane Phospholipids (PC, SM, PE) & Lens Crystallin Peptides",
            "markers": {
                734.569: {"name": "PC(32:0)", "formula": "C40H80NO8P", "adduct": "[M+H]+", "theor_mz": 734.5694, "class": "Phosphatidylcholine"},
                756.551: {"name": "PC(32:0)", "formula": "C40H79NNaO8P", "adduct": "[M+Na]+", "theor_mz": 756.5514, "class": "Sodium Adduct"},
                760.585: {"name": "PC(34:1)", "formula": "C42H82NO8P", "adduct": "[M+H]+", "theor_mz": 760.5851, "class": "Major Membrane PC"},
                782.567: {"name": "PC(34:1)", "formula": "C42H81NNaO8P", "adduct": "[M+Na]+", "theor_mz": 782.5670, "class": "Sodium Adduct"},
                798.541: {"name": "PC(34:1)", "formula": "C42H81KNO8P", "adduct": "[M+K]+", "theor_mz": 798.5410, "class": "Potassium Adduct"},
                788.616: {"name": "PC(36:1)", "formula": "C44H86NO8P", "adduct": "[M+H]+", "theor_mz": 788.6164, "class": "Membrane Phospholipid"},
                810.601: {"name": "PC(38:4)", "formula": "C46H84NO8P", "adduct": "[M+H]+", "theor_mz": 810.6007, "class": "Polyunsaturated PC"},
            },
        }
    elif any(k in full_str for k in ["bladder", "harnblase", "urinary"]):
        return {
            "sample_name": "Mouse Urinary Bladder (Harnblase)",
            "tissue_type": "Mammalian Urinary Bladder",
            "organism": "Mus musculus (Mouse)",
            "source_origin": source_loc or source_name or "Mouse Bladder Dataset",
            "modality": "AP-SMALDI High-Res",
            "polarity": polarity,
            "expected_classes": "Mammalian Tissue Phospholipids (PC, PE, PI) & Sphingomyelins",
            "markers": {
                760.585: {"name": "PC(34:1)", "formula": "C42H82NO8P", "adduct": "[M+H]+", "theor_mz": 760.5851, "class": "Mammalian Membrane PC"},
                782.567: {"name": "PC(34:1)", "formula": "C42H81NNaO8P", "adduct": "[M+Na]+", "theor_mz": 782.5670, "class": "Sodium Adduct"},
                798.541: {"name": "PC(34:1)", "formula": "C42H81KNO8P", "adduct": "[M+K]+", "theor_mz": 798.5410, "class": "Potassium Adduct"},
            },
        }
    elif any(k in full_str for k in ["colon", "colad", "adenocarcinoma"]):
        return {
            "sample_name": "Human Colon Adenocarcinoma",
            "tissue_type": "Human Clinical Colorectal Tumor",
            "organism": "Homo sapiens (Human)",
            "source_origin": source_loc or source_name or "Colon Adenocarcinoma Dataset",
            "modality": "DESI-MS",
            "polarity": polarity,
            "expected_classes": "Cancer-associated Lipids (PI, PG, PE), Free Fatty Acids",
            "markers": {
                281.249: {"name": "Oleic acid", "formula": "C18H33O2", "adduct": "[M-H]-", "theor_mz": 281.2486, "class": "Free Fatty Acid"},
                303.233: {"name": "Arachidonic acid", "formula": "C20H31O2", "adduct": "[M-H]-", "theor_mz": 303.2329, "class": "Polyunsaturated Fatty Acid"},
                885.550: {"name": "PI(38:4)", "formula": "C47H76O13P", "adduct": "[M-H]-", "theor_mz": 885.5499, "class": "Phosphatidylinositol"},
            },
        }
    else:
        default_markers = {}
        if "neg" in polarity.lower():
            default_markers = {
                281.249: {"name": "Oleic acid", "formula": "C18H33O2", "adduct": "[M-H]-", "theor_mz": 281.2486, "class": "Free Fatty Acid"},
                303.233: {"name": "Arachidonic acid", "formula": "C20H31O2", "adduct": "[M-H]-", "theor_mz": 303.2329, "class": "Polyunsaturated Fatty Acid"},
            }
        else:
            default_markers = {
                760.585: {"name": "PC(34:1)", "formula": "C42H82NO8P", "adduct": "[M+H]+", "theor_mz": 760.5851, "class": "Major Membrane Phospholipid"},
                782.567: {"name": "PC(34:1)", "formula": "C42H81NNaO8P", "adduct": "[M+Na]+", "theor_mz": 782.5670, "class": "Sodium Adduct"},
                734.569: {"name": "PC(32:0)", "formula": "C40H80NO8P", "adduct": "[M+H]+", "theor_mz": 734.5694, "class": "Phosphatidylcholine"},
            }
        return {
            "sample_name": os.path.basename(imzml_path),
            "tissue_type": "Biological Sample",
            "organism": "Unspecified",
            "source_origin": source_loc or source_name or "imzML Header",
            "modality": modality,
            "polarity": polarity,
            "expected_classes": "Metabolites & Lipids",
            "markers": default_markers,
        }
