"""
Compute couplings to gravitational waves in TT-gauge, axions, dark photons and millicharged dark matter from cavity-field CSV data.

This module reads electromagnetic field maps exported from COMSOL, assigns finite-volume
weights to sampled grid points, and evaluates couplings to GWs and dark photons over a scan of
incident angles, and a single coupling to axions. Each input mode file is saved as a pickle file 
containing a DataFrame with the scan angles and coupling values.

Main modules
------------
numpy
    Numerical array operations, complex arithmetic, trigonometric functions, and sums.
pandas
    CSV input, table cleanup, grouping repeated grid points, and saving results.
pathlib
    Safer, platform-independent path handling for input and output files.
itertools
    Cartesian product of the beta and phi angle grids.
multiprocessing
    Parallel evaluation of independent angle points.
tqdm
    Progress bar for the scan.
argparse
    Command-line options for selecting a mode, CSV files, angle grid, z range,
    and worker processes.

Expected CSV format
-------------------
The CSV file is expected to contain eight columns after skipping the first eight header
rows:
    x, y, z, Ex, Ey, Ez, normE, normD
Coordinates are assumed to be in mm. Field values may be real or complex strings using
"i" as the imaginary unit.
"""

import argparse
import itertools
import multiprocessing as mp
import re
from pathlib import Path
import pickle

import numpy as np
import pandas as pd
from tqdm import tqdm


EPSILON_0 = 8.854e-12
SPEED_OF_LIGHT = 2.998e8
PLANCK_CONSTANT_EV_S = 4.1357e-15


def particle_mass_ev(coupling_type, freq_hz):
    """Mass [eV] of the particle that a mode at freq_hz is resonant with, or None for (massless) GWs."""
    if coupling_type == "gw":
        return None
    if coupling_type == "mdm":
        # The mDM signal oscillates at twice the field mass, omega = 2 m_phi
        return PLANCK_CONSTANT_EV_S * freq_hz / 2.0
    # axion and dark photon: non-relativistic dark matter, omega = m
    return PLANCK_CONSTANT_EV_S * freq_hz


MODE_FILES = {
    "TE011": "FLASH_LF_TE011_218.3MHz.csv",
    "TM010": "FLASH_LF_TM010_129.0MHz.csv",
}


def _axis_node_weights(unique_coords):
    """Return sorted grid nodes and trapezoidal node weights along one axis."""
    nodes = np.sort(np.unique(unique_coords))
    if len(nodes) < 2:
        return nodes, np.ones_like(nodes, dtype=float)

    spacing = np.diff(nodes)
    weights = np.empty_like(nodes, dtype=float)
    weights[0] = spacing[0] / 2.0
    weights[-1] = spacing[-1] / 2.0
    if len(nodes) > 2:
        weights[1:-1] = (spacing[:-1] + spacing[1:]) / 2.0
    return nodes, weights


def _local_z_node_weights_per_xy(df, z_nodes_global, z_weights_global):
    """
    Assign z-direction integration weights for each local (x, y) column.

    Some (x, y) positions may have only one sampled z point. In that case, the nearest
    global z-node weight is used as a fallback.
    """
    dz_out = np.empty(len(df), dtype=float)

    for (_, _), block in df.groupby(["x", "y"], sort=False):
        z_values = block["z"].to_numpy()
        row_index = block.index.to_numpy()

        z_sorted = np.sort(z_values)
        if len(z_sorted) >= 2:
            _, z_weights_local = _axis_node_weights(z_sorted)
            sort_order = np.argsort(z_values)
            dz_out[row_index[sort_order]] = z_weights_local
            continue

        nearest_index = np.searchsorted(z_nodes_global, z_values[0])
        if nearest_index == len(z_nodes_global) or (
            nearest_index > 0
            and abs(z_values[0] - z_nodes_global[nearest_index - 1])
            < abs(z_values[0] - z_nodes_global[nearest_index])
        ):
            nearest_index = max(nearest_index - 1, 0)
        dz_out[row_index] = z_weights_global[nearest_index]

    return dz_out


def _xy_node_weights(df):
    """Assign per-point trapezoidal integration weights in the x and y directions."""
    x_nodes, x_weights = _axis_node_weights(df["x"])
    y_nodes, y_weights = _axis_node_weights(df["y"])

    x_index = np.searchsorted(x_nodes, df["x"].to_numpy())
    y_index = np.searchsorted(y_nodes, df["y"].to_numpy())
    return x_weights[x_index], y_weights[y_index]


def phase(z_m, wave_number):
    """Return the TT phase factor for propagation coordinate z_m and wave number k."""
    return np.exp(1j * z_m * wave_number)


def _convert_complex_columns(df):
    """Convert COMSOL-style complex strings to Python complex values."""
    for column in ["Ex", "Ey", "Ez", "normE", "normD"]:
        df[column] = df[column].apply(lambda value: complex(str(value).replace("i", "j")))
    return df


def extract_fields_from_data(df_raw):
    df = _convert_complex_columns(df_raw.copy())
    df = df.groupby(["x", "y", "z"], as_index=False).mean()

    dx_pt, dy_pt = _xy_node_weights(df[["x", "y", "z"]])
    z_nodes_global, z_weights_global = _axis_node_weights(df["z"])
    dz_pt = _local_z_node_weights_per_xy(df[["x", "y", "z"]], z_nodes_global, z_weights_global)

    volume_weights = dx_pt * dy_pt * dz_pt * 1e-9  # mm^3 -> m^3

    x_mm = df["x"].to_numpy()
    y_mm = df["y"].to_numpy()
    z_mm = df["z"].to_numpy()

    x = x_mm * 1e-3
    y = y_mm * 1e-3
    z = z_mm * 1e-3
    
    z_center_m = 0.5 * (z_mm.min() + z_mm.max()) * 1e-3
    z_centered = z - z_center_m

    coords = [x, y, z_centered]

    ex = df["Ex"].to_numpy(complex)
    ey = df["Ey"].to_numpy(complex)
    ez = df["Ez"].to_numpy(complex)
    Es = [ex, ey, ez]

    norm_e = df["normE"].to_numpy(complex)
    norm_d = df["normD"].to_numpy(complex)

    cavity_volume = float(np.sum(volume_weights))
    normalization_integral = np.sum(volume_weights * norm_e * np.conjugate(norm_d) / EPSILON_0)

    denominator = cavity_volume * normalization_integral
    
    return coords, Es, volume_weights, denominator


def coupling(integrand_fn, denominator, volume_weights, *args, **kwargs):
    integrands = integrand_fn(*args, **kwargs)

    if not isinstance(integrands, (list, tuple)):
        integrands = [integrands]

    results = []

    for g in integrands:
        I = np.sum(volume_weights * g)
        results.append(np.abs(I)**2 / denominator)

    results = np.real(results)

    return results[0] if len(results) == 1 else results


def gw_tt_integrand(beta, phi, coords, Es, freq_hz):
    x, y, z = coords
    ex, ey, ez = Es

    y_phi = y * np.cos(phi) - x * np.sin(phi)
    ex_phi = ex * np.cos(phi) + ey * np.sin(phi)
    ey_phi = ey * np.cos(phi) - ex * np.sin(phi)

    wave_number = 2.0 * np.pi * freq_hz / SPEED_OF_LIGHT
    sin_beta = np.sin(beta)
    cos_beta = np.cos(beta)

    propagation_coordinate = sin_beta * y_phi + cos_beta * z
    tt_phase = phase(-propagation_coordinate, wave_number)  # exp(-i k.x), as in the analytical code

    j_eff_x = sin_beta * tt_phase
    j_eff_y = sin_beta * cos_beta * tt_phase
    j_eff_z = sin_beta**2 * tt_phase

    parallel = ex_phi * j_eff_x
    cross = ey_phi * j_eff_y - ez * j_eff_z

    return [parallel, cross]


def axion_integrand(Es):
    _, _, ez = Es

    return ez


def mdm_integrand(coords, Es, length_m):
    """Millicharged-DM source j = z_hat x rho / length, circulating around the magnet axis at x = y = 0."""
    x, y, _ = coords
    ex, ey, _ = Es

    return (ex * (-y) + ey * x) / length_m


def vector_integrand(beta, phi, Es):
    ex, ey, ez = Es
    sin_beta = np.sin(beta)
    cos_beta = np.cos(beta)

    ey_phi = ey * np.cos(phi) - ex * np.sin(phi)

    return ey_phi * sin_beta + ez * cos_beta


def scalar_integrand(beta, phi, coords, Bs, wave_number):
    # Not wired into the CLI: the COMSOL CSVs contain no B-field columns.
    x, y, z = coords
    bx, by, bz = Bs
    
    y_phi = y * np.cos(phi) - x * np.sin(phi)

    sin_beta = np.sin(beta)
    cos_beta = np.cos(beta)

    propagation_coordinate = sin_beta * y_phi + cos_beta * z
    scalar_phase = phase(propagation_coordinate, wave_number)

    return bz * scalar_phase


def mean_calc(coupling, beta):
    weights = np.sin(beta)

    return np.sum(coupling * weights) / np.sum(weights)


def _worker_angle(task):
    beta, phi, integrand_fn, coupling_args, volume_weights, denominator = task

    return coupling(integrand_fn, denominator, volume_weights, beta, phi, *coupling_args)


def load_field_csv(csv_path):
    """Load one field-map CSV file and assign the expected column names."""
    df = pd.read_csv(csv_path, skiprows=8)
    df.columns = ["x", "y", "z", "Ex", "Ey", "Ez", "normE", "normD"]
    return df.dropna()


def parse_mode_and_frequency(csv_path):
    """
    Infer the cavity mode name and frequency from a filename.

    Expected filename examples:
        FLASH_LF_TE011_218.3MHz.csv
        FLASH_LF_TE011_218.3MHz_sample.csv
    """
    name = Path(csv_path).name
    mode_match = re.search(r"_(TE\d+|TM\d+)_", name)
    freq_match = re.search(r"_([0-9]+(?:\.[0-9]+)?)MHz", name)

    if mode_match is None or freq_match is None:
        raise ValueError(
            f"Could not infer mode/frequency from filename: {name}. "
            "Expected a name like FLASH_LF_TE011_218.3MHz.csv."
        )

    mode = mode_match.group(1)
    freq_mhz = float(freq_match.group(1))
    return mode, freq_mhz * 1e6


def run_scan_for_csv(csv_path, coupling_type, z_min_mm=0.0, z_max_mm=1500.0, n_angles=201, n_processes=6, output_dir=None, radius_mm=None):
    """Run the coupling scan for one CSV file."""
    csv_path = Path(csv_path)
    output_dir = Path(output_dir) if output_dir is not None else csv_path.parent

    mode, freq_hz = parse_mode_and_frequency(csv_path)
    print(f"Input: {csv_path}")
    print(f"Mode: {mode}, frequency: {freq_hz / 1e6:.3f} MHz")

    df = load_field_csv(csv_path)
    print("z range before cut [mm]:", np.max(df["z"]) - np.min(df["z"]))

    df = df[(df["z"] >= z_min_mm) & (df["z"] <= z_max_mm)]
    print(
        "x unique:", len(df["x"].unique()),
        "y unique:", len(df["y"].unique()),
        "z unique:", len(df["z"].unique()),
    )

    single_z_groups = sum(1 for _, group in df.groupby(["x", "y"]) if group["z"].nunique() == 1)
    total_groups = df.groupby(["x", "y"]).ngroups
    print(f"(x,y) groups: {total_groups}, single-z groups: {single_z_groups}")

    coords, Es, volume_weights, denominator = extract_fields_from_data(df)

    if coupling_type == "axion":

        label = "axion"

        result = coupling(
            axion_integrand,
            denominator,
            volume_weights,
            Es,
        )

        df_results = pd.DataFrame({
            "coupling": [result]
        })

        pickle_data = {
                "results": df_results,
                "summary": {
                    "mean": result,
                    "max": result
                }
            }

        print(f"Axion coupling computed to be {result:.5f}")

    elif coupling_type == "mdm":

        label = "mDM"

        if radius_mm is None:
            radius_mm = float(np.max(np.hypot(df["x"], df["y"])))
            print(f"No --radius-mm given; using the largest sampled radius {radius_mm:.2f} mm (grid-resolution estimate)")
        length_m = radius_mm * 1e-3

        result = coupling(
            mdm_integrand,
            denominator,
            volume_weights,
            coords,
            Es,
            length_m,
        )

        df_results = pd.DataFrame({
            "coupling": [result]
        })
        df_results.attrs = {"mdm_length": length_m}

        pickle_data = {
                "results": df_results,
                "summary": {
                    "mean": result,
                    "max": result
                }
            }

        print(f"Millicharged DM coupling computed to be {result:.5f} (length = {length_m:.4f} m)")
    
    else:

        phis = np.linspace(0.0, 2.0 * np.pi, n_angles)
        betas = np.linspace(0.0, np.pi, n_angles)
        angle_pairs = list(itertools.product(betas, phis))

        if coupling_type == "gw":
            
            label = "TT_gauge"

            coupling_args = (coords, Es, freq_hz)
            integrand_fn = gw_tt_integrand

        elif coupling_type == "dp":

            label = "DP"

            coupling_args = (Es,)
            integrand_fn = vector_integrand

        else:
            raise ValueError("Invalid coupling type.")

        tasks = [
            (beta, phi, integrand_fn, coupling_args, volume_weights, denominator) for beta, phi in angle_pairs
        ]

        if n_processes == 1:
            results = [_worker_angle(task) for task in tqdm(tasks, total=len(tasks))]
        else:
            with mp.Pool(processes=n_processes) as pool:
                results = list(tqdm(pool.imap(_worker_angle, tasks), total=len(tasks)))

        if coupling_type == "gw":

            records = [
                {"beta": beta, "phi": phi, "coupling_parallel": coupling_p, "coupling_cross": coupling_c}
                for (beta, phi), (coupling_p, coupling_c) in zip(angle_pairs, results)
            ]

            df_results = pd.DataFrame(records)

            mean_coupling_p = mean_calc(df_results["coupling_parallel"].to_numpy(), df_results["beta"].to_numpy())
            max_coupling_p = np.max(df_results["coupling_parallel"].to_numpy())
            mean_coupling_c = mean_calc(df_results["coupling_cross"].to_numpy(), df_results["beta"].to_numpy())
            max_coupling_c = np.max(df_results["coupling_cross"].to_numpy())

            pickle_data = {
                "results": df_results,
                "summary": {
                    "mean_p": mean_coupling_p,
                    "max_p": max_coupling_p,
                    "mean_c": mean_coupling_c,
                    "max_c": max_coupling_c,
                    "mean": mean_coupling_p + mean_coupling_c,
                    "max": np.max(df_results["coupling_parallel"].to_numpy()+df_results["coupling_cross"].to_numpy()),
                }
            }

            print(f"GW TT-gauge mean parallel coupling computed to be {mean_coupling_p:.5f}")
            print(f"GW TT-gauge max parallel coupling computed to be {max_coupling_p:.5f}")
            print(f"GW TT-gauge mean cross coupling computed to be {mean_coupling_c:.5f}")
            print(f"GW TT-gauge max cross coupling computed to be {max_coupling_c:.5f}")

        if coupling_type == "dp":

            records = [
                {"beta": beta, "phi": phi, "coupling": coupling}
                for (beta, phi), (coupling) in zip(angle_pairs, results)
            ]

            df_results = pd.DataFrame(records)

            mean_coupling = mean_calc(df_results["coupling"].to_numpy(), df_results["beta"].to_numpy())
            max_coupling = np.max(df_results["coupling"].to_numpy())

            pickle_data = {
                "results": df_results,
                "summary": {
                    "mean": mean_coupling,
                    "max": max_coupling,
                }
            }

            print(f"Dark photon coupling for isotropic signal computed to be {mean_coupling:.5f}")
            print(f"Maximum dark photon coupling for a polarised signal computed to be {max_coupling:.5f}")
        

    mass_ev = particle_mass_ev(coupling_type, freq_hz)
    if mass_ev is not None:
        pickle_data["results"].attrs["mass_ev"] = mass_ev
        print(f"Particle mass probed by the mode: m = {mass_ev:.4e} eV")

    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / f"{label}_{mode}_{freq_hz / 1e6:.4f}MHz.pkl"
    
    with open(output_path, "wb") as f:
        pickle.dump(pickle_data, f)
        
    print(f"Saved: {output_path}")
    return output_path


def discover_csv_files(folder, filename_filter=""):
    """Return CSV files in a folder, optionally restricted by a substring filter."""
    folder = Path(folder)
    return sorted(
        path for path in folder.glob("*.csv")
        if "MHz" in path.name and (not filename_filter or filename_filter in path.name)
    )


def resolve_mode_csv(mode, data_dir="data"):
    """Return the CSV path corresponding to a named mode stored in data_dir."""
    if mode not in MODE_FILES:
        valid_modes = ", ".join(MODE_FILES)
        raise ValueError(f"Unknown mode {mode!r}. Available modes: {valid_modes}")
    return Path(data_dir) / MODE_FILES[mode]


def run_scan(csv_files=None, folder=None, filename_filter="", **kwargs):
    """
    Run the scan for explicit CSV files or for matching files in a folder.

    Use csv_files for clear examples and production jobs with known inputs.
    Use folder plus filename_filter for batch processing many modes in one directory.
    """
    if csv_files is None:
        if folder is None:
            raise ValueError("Provide either csv_files or folder.")
        csv_files = discover_csv_files(folder, filename_filter=filename_filter)

    if not csv_files:
        raise FileNotFoundError("No matching CSV files were found.")

    outputs = []
    for csv_file in csv_files:
        outputs.append(run_scan_for_csv(csv_file, **kwargs))
    return outputs


def parse_args():
    """Parse command-line options for mode-based or explicit CSV processing."""
    parser = argparse.ArgumentParser(
        description="Compute coupling from cavity-field CSV files."
    )
    parser.add_argument(
        "--source",
        choices=["gw", "axion", "dp", "mdm"],
        default="gw",
        help="Choose which particle the coupling is computed for.",
    )
    parser.add_argument(
        "--mode",
        choices=sorted(MODE_FILES),
        help="Mode to process using the built-in data/MODE filename map, e.g. TE011 or TM010.",
    )
    parser.add_argument(
        "--csv",
        nargs="+",
        help="Explicit CSV file(s) to process. Overrides --mode if provided.",
    )
    parser.add_argument(
        "--data-dir",
        default="data",
        help="Folder containing the full CSV files used by --mode. Default: data.",
    )
    parser.add_argument(
        "--folder",
        help="Optional folder scan for advanced batch use. Used only when neither --csv nor --mode is provided.",
    )
    parser.add_argument(
        "--filename-filter",
        default="",
        help="Optional substring filter for --folder mode. Not needed for --mode or --csv.",
    )
    parser.add_argument("--z-min-mm", type=float, default=0.0, help="Minimum z value kept in the scan [mm].")
    parser.add_argument("--z-max-mm", type=float, default=1500.0, help="Maximum z value kept in the scan [mm].")
    parser.add_argument("--n-angles", type=int, default=201, help="Number of beta and phi grid points.")
    parser.add_argument("--n-processes", type=int, default=6, help="Number of multiprocessing workers.")
    parser.add_argument("--output-dir", default="results", help="Folder for output pickle files. Default: results.")
    parser.add_argument("--radius-mm", type=float, default=None, help="Cavity radius [mm] normalising the mDM source. Default: largest sampled radius in the CSV.")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()

    common_kwargs = dict(
        z_min_mm=args.z_min_mm,
        z_max_mm=args.z_max_mm,
        n_angles=args.n_angles,
        n_processes=args.n_processes,
        output_dir=args.output_dir,
        radius_mm=args.radius_mm,
    )

    if args.csv:
        run_scan(csv_files=args.csv, coupling_type=args.source, **common_kwargs)
    elif args.mode:
        run_scan(csv_files=[resolve_mode_csv(args.mode, args.data_dir)], coupling_type=args.source, **common_kwargs)
    else:
        run_scan(
            folder=args.folder or args.data_dir,
            filename_filter=args.filename_filter,
            coupling_type=args.source,
            **common_kwargs,
        )
