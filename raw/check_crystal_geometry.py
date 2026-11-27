"""Recalculate two geometry tables from the distributed relaxed crystal coordinates.

Run with Python and NumPy from any directory. Atom indices follow the extended
XYZ file, starting at one. Distances are in angstroms. A near-translation tests
the geometry of the supplied model and does not establish its space group.
"""

import csv
from itertools import product
from pathlib import Path
import re

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CONTACTS = {"R4_pCl": "Cl", "R4_pBr": "Br", "R5_pI": "I"}
FOUR_ANION_MODELS = ("R4_pCl", "R6_mBr", "R6_4CCH")


def read_crystal(salt):
    lines = (ROOT / "structures" / "crystals" / f"{salt}.extxyz").read_text().splitlines()
    lattice = re.search(r'Lattice="([^"]+)"', lines[1]).group(1)
    cell = np.fromstring(lattice, sep=" ").reshape(3, 3)
    atoms = [line.split() for line in lines[2:] if line.strip()]
    if len(atoms) != int(lines[0]):
        raise ValueError(f"Atom count differs from header in {salt}")
    elements = np.array([atom[0] for atom in atoms])
    cartesian = np.array([atom[1:4] for atom in atoms], dtype=float)
    return elements, cartesian @ np.linalg.inv(cell), cell


def minimum_images(sources, targets, cell):
    """Shortest periodic source-to-target vectors, including for oblique cells."""
    delta = targets[None, :, :] - sources[:, None, :]
    wrapped = (delta - np.rint(delta)) @ cell
    vectors = wrapped.copy()
    best = np.sum(wrapped**2, axis=-1)
    # The wrapped image bounds the shortest distance from above. Column norms
    # of the inverse lattice bound the fractional components of a shorter vector.
    upper = np.sqrt(best.max())
    limits = np.floor(0.5 + upper * np.linalg.norm(np.linalg.inv(cell), axis=0)).astype(int)
    for shift in product(*(range(-n, n + 1) for n in limits)):
        if not any(shift):
            continue
        candidate = wrapped + np.asarray(shift) @ cell
        squared = np.einsum("...i,...i->...", candidate, candidate)
        nearer = squared < best
        best[nearer] = squared[nearer]
        vectors[nearer] = candidate[nearer]
    return vectors, np.sqrt(best)


def nearest_contact(salt, halogen):
    elements, frac, cell = read_crystal(salt)
    x_ids = np.flatnonzero(elements == halogen)
    s_ids = np.flatnonzero(elements == "S")
    xs, distances = minimum_images(frac[x_ids], frac[s_ids], cell)
    x, s = np.unravel_index(distances.argmin(), distances.shape)
    xc, xc_distances = minimum_images(frac[x_ids], frac[elements == "C"], cell)
    carbon_vectors = xc[np.arange(len(x_ids)), xc_distances.argmin(axis=1)]
    def contact_angle(halogen_index, sulfur_index):
        cx, sx = carbon_vectors[halogen_index], xs[halogen_index, sulfur_index]
        cosine = np.dot(cx, sx) / (np.linalg.norm(cx) * np.linalg.norm(sx))
        return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    _, sv = minimum_images(frac[s_ids], frac[elements == "V"], cell)
    donors = sv.min(axis=1) < 2.7
    donor_x, donor_s = np.unravel_index(np.where(donors, distances, np.inf).argmin(), distances.shape)
    _, sc = minimum_images(frac[s_ids[[s]]], frac[elements == "C"], cell)
    if donors[s]:
        site = "V-bound"
    elif np.count_nonzero(sc < 2.0) == 2:
        site = "outer-ring"
    else:
        site = "terminal"
    return {
        "salt_id": salt, "halogen": halogen, "halogen_atom": x_ids[x] + 1,
        "sulfur_atom": s_ids[s] + 1, "sulfur_class": site,
        "x_s_distance_A": f"{distances[x, s]:.6f}", "c_x_s_angle_deg": f"{contact_angle(x, s):.4f}",
        "contacted_s_to_nearest_v_A": f"{sv[s].min():.6f}",
        "shortest_any_x_to_v_bound_s_A": f"{distances[donor_x, donor_s]:.6f}",
        "c_x_v_bound_s_angle_deg": f"{contact_angle(donor_x, donor_s):.4f}",
    }


def translation_check(salt):
    elements, frac, cell = read_crystal(salt)
    heavy = elements != "H"
    candidates = []
    for shift in product((0, 0.5), repeat=3):
        if not any(shift):
            continue
        residuals = np.empty(len(elements))
        bijective = True
        for element in np.unique(elements):
            selection = elements == element
            positions = frac[selection]
            _, distances = minimum_images(positions + shift, positions, cell)
            partners = distances.argmin(axis=1)
            residuals[selection] = distances[np.arange(len(positions)), partners]
            if np.unique(partners).size != len(positions):
                bijective = False
        rms = np.sqrt(np.mean(residuals[heavy] ** 2))
        candidates.append((rms, shift, residuals, bijective))
    rms, shift, residuals, bijective = min(candidates, key=lambda entry: entry[0])
    return {
        "salt_id": salt, "shift_a": shift[0], "shift_b": shift[1], "shift_c": shift[2],
        "heavy_atom_rms_A": f"{rms:.6f}", "heavy_atom_max_A": f"{residuals[heavy].max():.6f}",
        "h_max_A": f"{residuals[~heavy].max():.6f}", "all_atom_max_A": f"{residuals.max():.6f}",
        "same_species_mapping_bijective": bijective,
    }


def average_ranks(values):
    """One-based midranks, including ties."""
    return [np.count_nonzero(values < v) + (np.count_nonzero(values == v) + 1) / 2 for v in values]


def print_sensitivity():
    with (ROOT / "data" / "mechanism_descriptors.csv").open(newline="") as file:
        rows = list(csv.DictReader(file))
    counts = np.array([int(row["V_per_cell"]) for row in rows])
    ratios = np.array([float(row["ratio_dense_s3"]) for row in rows])
    named_models = np.array([row["salt"] in FOUR_ANION_MODELS for row in rows])
    for label, values in (("Supplied cells", counts), ("Three near-centered cells counted as two",
                                                       np.where(named_models, 2, counts))):
        rho = np.corrcoef(average_ranks(values), average_ranks(ratios))[0, 1]
        print(f"{label}: Spearman rho = {rho:.4f} at sigma = 3 cm^-1 ({len(rows)} models)")


def write_table(filename, rows):
    with (ROOT / "data" / filename).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    write_table("nearest_halogen_sulfur_contacts.csv", [nearest_contact(s, x) for s, x in CONTACTS.items()])
    write_table("cell_translation_checks.csv", [translation_check(s) for s in FOUR_ANION_MODELS])
    print_sensitivity()
