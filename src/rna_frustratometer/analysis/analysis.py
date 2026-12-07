from __future__ import annotations

import json
from importlib import import_module
from importlib.resources import files
from math import isfinite
from pathlib import Path
from string import ascii_letters

from gemmi import Structure, find_tabulated_residue

from ..contacts import ContactIndices, ResidueId
from ..frustration import FrustrationClass, MutationalFrustration
from ..pipeline import AnalysisResult
from ..structures import BASE_REFERENCE_ATOMS, load_structure_from_file_path, select_model

Point2D = tuple[float, float]
ContactScore = tuple[ResidueId, ResidueId, float | None]

_VIEW_GROUP = {
    FrustrationClass.HIGHLY_FRUSTRATED: "low",
    FrustrationClass.NEUTRAL: "neutral",
    FrustrationClass.MINIMALLY_FRUSTRATED: "high",
    FrustrationClass.UNDEFINED: "undefined",
}


def _read_thresholds(saved: object) -> tuple[float, float]:
    if isinstance(saved, str):
        low, high = saved.split("---")
    elif isinstance(saved, dict):
        low, high = saved["low"], saved["high"]
    else:
        raise ValueError("No saved thresholds. Pass thresholds=(low, high).")
    return float(low), float(high)


def _prepare_view_structure(
    structure_path: Path, model_id: int, dbn_sequences: list[str]
) -> tuple[Structure, list[ResidueId], str, list[list[float]]]:
    structure = select_model(load_structure_from_file_path(structure_path), model_id)
    if len(structure) != 1:
        raise ValueError(f"Model index {model_id} not found in {structure_path}.")

    structure.setup_entities()
    structure.remove_ligands_and_waters()
    structure.remove_alternative_conformations()
    parents = {
        (m.chain_name, str(m.res_id.seqid), m.res_id.name): m.parent_comp_id
        for m in structure.mod_residues
    }

    residue_ids: list[ResidueId] = []
    bases: list[str] = []
    positions: list[list[float]] = []

    chain_index = 0
    for chain in structure[0]:
        chain_nodes: list[tuple[ResidueId, str, list[float], bool]] = []
        for residue in chain:
            residue_id = (chain.name, str(residue.seqid))
            base = parents.get((*residue_id, residue.name), residue.name)
            if base not in BASE_REFERENCE_ATOMS:
                base = find_tabulated_residue(base).one_letter_code.upper()

            atom_name = BASE_REFERENCE_ATOMS.get(base)
            if atom_name is None:
                raise ValueError(f"Unknown RNA residue at {residue_id}: {residue.name}")

            atom = next((atom for atom in residue if atom.name == atom_name), None)
            if atom is None:
                continue

            chain_nodes.append(
                (residue_id, base, atom.pos.tolist(), residue.name in BASE_REFERENCE_ATOMS)
            )

        if not chain_nodes:
            continue
        if chain_index >= len(dbn_sequences):
            raise ValueError(f"No scored sequence for chain {chain.name}.")

        expected = dbn_sequences[chain_index]
        chain_index += 1
        chain_sequence = "".join(base for _, base, _, _ in chain_nodes)
        if not chain_sequence.startswith(expected) or any(
            canonical for _, _, _, canonical in chain_nodes[len(expected) :]
        ):
            raise ValueError(
                f"Structure sequence differs from the scored RNA in chain {chain.name}."
            )

        for residue_id, base, position, _ in chain_nodes[: len(expected)]:
            residue_ids.append(residue_id)
            bases.append(base)
            positions.append(position)

    if chain_index != len(dbn_sequences):
        raise ValueError("The DBN sequence and chain breaks must match the selected RNA.")

    return structure, residue_ids, "".join(bases), positions


def _read_dbn(dbn_path: Path) -> tuple[list[str], list[str]]:
    lines = dbn_path.read_text(encoding="utf-8-sig").splitlines()
    lines = [line.strip() for line in lines if line.strip() and not line.lstrip().startswith(">")]

    if len(lines) != 2:
        raise ValueError("Expected a sequence and a dot-bracket line in the DBN file.")
    dbn_sequence, notation = lines
    sequences = dbn_sequence.upper().split("&")
    segments = notation.split("&")
    if list(map(len, segments)) != list(map(len, sequences)) or "" in sequences:
        raise ValueError("The DBN sequence and notation must have matching chain breaks.")
    return sequences, segments


def _layout_secondary_structure(
    segments: list[str],
) -> tuple[list[Point2D], list[ContactIndices]]:
    rna = import_module("RNA")

    dbn = "".join(segments)
    if any(symbol not in ".()[]{}<>" + ascii_letters for symbol in dbn):
        raise ValueError("Unsupported symbol in dot-bracket notation.")

    table = rna.ptable(dbn, rna.BRACKETS_ANY)
    if table is None:
        raise ValueError("Unbalanced dot-bracket notation.")

    pairs = [(i, table[i + 1] - 1) for i in range(len(dbn)) if table[i + 1] > i + 1]

    positions: list[Point2D] = []
    start = 0
    left = 16.0

    for segment in segments:
        end = start + len(segment)

        planar = "".join(
            dbn[i] if dbn[i] in "()" and start <= table[i + 1] - 1 < end else "."
            for i in range(start, end)
        )
        coords = [(0.0, 0.0)]
        if len(planar) > 1:
            xy = rna.get_xy_coordinates(planar)
            coords = [(float(xy.get(i).X), float(xy.get(i).Y)) for i in range(len(planar))]

        min_x = min(x for x, _ in coords)
        min_y = min(y for _, y in coords)
        for x, y in coords:
            positions.append((left + x - min_x, 16 + y - min_y))

        left += max(x for x, _ in coords) - min_x + 45
        start = end

    return positions, pairs


def visualize_frustration(
    result: AnalysisResult | Path,
    structure_path: Path,
    dbn_path: Path,
    html_path: Path,
    *,
    thresholds: tuple[float, float] | None = None,
) -> Path:
    """Write a combined 3D and secondary-structure frustration map."""
    scores: list[ContactScore] = []

    if isinstance(result, Path):
        saved = json.loads(result.read_text(encoding="utf-8-sig"))
        rna_model_id = saved["rna_model_id"]
        rna_sequence = saved["rna_sequence"]
        metadata = saved["metadata"]

        if thresholds is None:
            thresholds = _read_thresholds(saved.get("classification_thresholds"))

        for row in saved["contact_frustrations"]:
            chain_i, seqid_i = row["residue_i"]
            chain_j, seqid_j = row["residue_j"]
            scores.append(((chain_i, seqid_i), (chain_j, seqid_j), row["frustration"]))
    else:
        rna_model_id = result.scan.rna_model_id
        rna_sequence = result.scan.rna_sequence
        metadata = result.scan.metadata

        if thresholds is None:
            thresholds = (result.frustration.low_threshold, result.frustration.high_threshold)

        for contact in result.frustration.contact_frustrations:
            scores.append((contact.residue_i, contact.residue_j, contact.frustration))

    low, high = thresholds
    if not isfinite(low) or not isfinite(high) or low >= high:
        raise ValueError("Expected finite thresholds with low < high.")

    model_id = metadata.get("model_id", 0)
    if not isinstance(model_id, int):
        raise ValueError("Expected an integer model index.")

    dbn_sequences, dbn_segments = _read_dbn(dbn_path)
    if "".join(dbn_sequences) != rna_sequence:
        raise ValueError("DBN sequence differs from the scored RNA sequence.")
    structure, ids, sequence, xyz = _prepare_view_structure(structure_path, model_id, dbn_sequences)

    index = {residue_id: i for i, residue_id in enumerate(ids)}
    if len(index) != len(ids):
        raise ValueError("Duplicate residue IDs in the selected model.")

    xy, pairs = _layout_secondary_structure(dbn_segments)
    nodes = [
        {"id": residue_id, "base": base, "xyz": pos3d, "xy": pos2d}
        for residue_id, base, pos3d, pos2d in zip(ids, sequence, xyz, xy, strict=True)
    ]

    contacts = []
    for a, b, score in scores:
        if a not in index or b not in index:
            raise ValueError(f"Contact {a}–{b} is missing from the selected model.")

        classification = MutationalFrustration.classify(score, low, high)
        contacts.append(
            {"i": index[a], "j": index[b], "f": score, "group": _VIEW_GROUP[classification]}
        )

    data = {
        "title": f"{rna_model_id} · {metadata.get('engine', 'F_total')}",
        "low": low,
        "high": high,
        "scoringCutoff": metadata.get("contact_cutoff_angstrom"),
        "nodes": nodes,
        "pairs": pairs,
        "contacts": contacts,
        "cif": structure.make_mmcif_document().as_string(),
    }

    template = files(__package__).joinpath("viewer.html").read_text(encoding="utf-8-sig")
    payload = json.dumps(data, allow_nan=False).replace("<", "\\u003c")
    html_path.parent.mkdir(parents=True, exist_ok=True)
    html_path.write_text(template.replace("__FRUSTRATION_DATA__", payload, 1), encoding="utf-8")
    return html_path
