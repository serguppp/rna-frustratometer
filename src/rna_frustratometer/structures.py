from collections.abc import Mapping
from math import isfinite
from pathlib import Path

from gemmi import (
    Position,
    ResidueKind,
    Structure,
    cif,
    find_tabulated_residue,
    make_structure_from_block,
    read_pdb_string,
    read_structure,
)

from .contacts import ContactIndices, ResidueId
from .formats import SupportedFormats

BASE_REFERENCE_ATOMS = {
    "A": "N9",
    "G": "N9",
    "C": "N1",
    "U": "N1",
}


def load_structure_from_file_path(path: str | Path) -> Structure:
    return read_structure(str(path))


def load_structure_from_file_content(file_content: str, file_format: SupportedFormats) -> Structure:
    if SupportedFormats.normalize_format(file_format) == SupportedFormats.MMCIF:
        cif_document = cif.read_string(file_content)
        structure = make_structure_from_block(cif_document.sole_block())
    else:
        structure = read_pdb_string(file_content)

    return structure


def remove_water_and_metal_ions(structure: Structure) -> None:
    structure.remove_waters()

    for model in structure:
        for chain in model:
            for index in range(len(chain) - 1, -1, -1):
                residue = chain[index]

                if len(residue) == 1 and residue[0].element.is_metal:
                    del chain[index]


def retain_rna_only(structure: Structure) -> None:
    for model in structure:
        for chain in model:
            for index in range(len(chain) - 1, -1, -1):
                residue = chain[index]
                info = find_tabulated_residue(residue.name)

                if info.kind != ResidueKind.RNA:
                    print(f"Removed: {chain.name}:{residue.seqid} ({residue.name})")
                    del chain[index]

    structure.remove_empty_chains()

    if not any(len(chain) for model in structure for chain in model):
        raise ValueError("No recognized RNA residues remain.")


def select_model(structure: Structure, selected_model_id: int = 0) -> Structure:
    clone = structure.clone()
    for model in reversed(range(len(structure))):
        if model != selected_model_id:
            del clone[model]

    return clone


def coarse_grain(structure: Structure, bead_list: Mapping[str, tuple[str, ...]]) -> Structure:
    for model in structure:
        for chain in model:
            for residue in chain:
                label = f"{chain.name}:{residue.seqid}"
                if residue.name not in bead_list:
                    raise ValueError(f"No atom mapping for {residue.name} at {label}")
                names = bead_list[residue.name]
                for name in names:
                    matches = [atom for atom in residue if atom.name == name]

                    atom = matches[0]
                    if atom.has_altloc() or not isfinite(atom.occ) or atom.occ <= 0:
                        raise ValueError(f"Expected an occupied {name} without altloc at {label}.")

                    if not all(map(isfinite, atom.pos.tolist())):
                        raise ValueError(f"Invalid coordinates of {name} at {label}.")
                for index in reversed(range(len(residue))):
                    if residue[index].name not in names:
                        del residue[index]

    return structure


def prepare_structure(
    structure: Structure,
    bead_list: Mapping[str, tuple[str, ...]],
    model_id: int = 0,
) -> Structure:

    model = select_model(structure, model_id)
    retain_rna_only(model)
    coarse_structure = coarse_grain(model, bead_list)
    return coarse_structure


def get_sequence(structure: Structure) -> str:
    sequence = []

    for chain in structure[0]:
        for residue in chain:
            sequence.append(residue.name)

    return "".join(sequence)


def get_residue_ids(structure: Structure) -> list[ResidueId]:
    residue_ids: list[ResidueId] = []
    for chain in structure[0]:
        for residue in chain:
            residue_ids.append((chain.name, str(residue.seqid)))

    return residue_ids


def get_base_positions(structure: Structure) -> list[Position]:
    base_positions: list[Position] = []
    for chain in structure[0]:
        for residue in chain:
            reference_atom = BASE_REFERENCE_ATOMS[residue.name]
            for atom in residue:
                if atom.name == reference_atom:
                    base_positions.append(atom.pos)
                    break
    return base_positions


def get_contact_indices(positions: list[Position], cutoff: float = 9.5) -> list[ContactIndices]:
    contacts: list[ContactIndices] = []
    for i_id, _ in enumerate(positions):
        for j_id in range(i_id + 1, len(positions)):
            distance = positions[i_id].dist(positions[j_id])
            if distance <= cutoff:
                contacts.append((i_id, j_id))
    return contacts
