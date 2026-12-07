import requests
from gemmi import (
    Atom,
    Element,
    EntityType,
    ResidueKind,
    Structure,
    cif,
    find_tabulated_residue,
    make_structure_from_block,
)

RNAGRAINY_URL = "https://rnagrainy.cs.put.poznan.pl"


NUCLEOSIDE_PHOSPHATE_NAMES = {"ADP", "ATP", "CDP", "CTP", "GDP", "GTP", "UDP", "UTP"}


def complete_terminal_phosphates(structure: Structure) -> Structure:
    structure = structure.clone()

    for model in structure:
        for chain in model:
            residue = next(
                (
                    r
                    for r in chain
                    if r.entity_type != EntityType.NonPolymer
                    and (
                        r.name in NUCLEOSIDE_PHOSPHATE_NAMES
                        or find_tabulated_residue(r.name).kind == ResidueKind.RNA
                    )
                ),
                None,
            )

            if residue is None:
                continue

            if residue.find_atom("P", "*") is not None:
                continue

            if residue.name in NUCLEOSIDE_PHOSPHATE_NAMES:
                pa = residue.find_atom("PA", "*")

                if pa is not None:
                    pa.name = "P"
                    continue

            o5 = residue.find_atom("O5'", "*")

            if o5 is None:
                raise ValueError(f"Missing P and O5' in {chain.name}:{residue.seqid}")

            phosphorus = Atom()
            phosphorus.name = "P"
            phosphorus.element = Element("P")
            phosphorus.pos = o5.pos
            phosphorus.occ = o5.occ
            phosphorus.b_iso = o5.b_iso

            residue.add_atom(phosphorus)

    return structure


def coarse_grain(
    structure: Structure,
    model: str,
) -> Structure:
    structure_content = structure.make_mmcif_document().as_string()

    response = requests.post(
        f"{RNAGRAINY_URL}/api/coarse-grain/file",
        files={
            "file": (
                "structure.mmcif",
                structure_content,
                "text/plain",
            )
        },
        data={"selected_model": model},
        timeout=120,
    )
    response.raise_for_status()

    result = response.json()
    coarse_url = result["files"]["coarse_mmcif_url"]

    response = requests.get(
        f"{RNAGRAINY_URL}{coarse_url}",
        timeout=120,
    )
    response.raise_for_status()

    document = cif.read_string(response.text)

    return make_structure_from_block(document.sole_block())
