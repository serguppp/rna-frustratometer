from collections.abc import Mapping
from math import isfinite
from pathlib import Path

from gemmi import (
    ResidueKind,
    Structure,
    cif,
    find_tabulated_residue,
    make_structure_from_block,
    read_pdb_string,
    read_structure,
)

from .formats import SupportedFormats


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


def coarse_grain(structure: Structure, bead_list: Mapping[str, tuple[str, ...]]) -> Structure:
    clone = structure.clone()

    for model in clone:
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

    return clone
