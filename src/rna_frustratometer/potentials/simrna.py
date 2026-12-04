from pathlib import Path

from gemmi import Structure

from ..contacts import Mutations

SIMRNA_BEADS = {
    "A": ("P", "C4'", "N9", "C2", "C6"),
    "G": ("P", "C4'", "N9", "C2", "C6"),
    "C": ("P", "C4'", "N1", "C2", "C4"),
    "U": ("P", "C4'", "N1", "C2", "C4"),
}


def score_structure(structure: Structure, engine: Path) -> float:
    return 0.0


def apply_mutations(input_structure: Structure, mutations: Mutations) -> Structure:
    mutant = input_structure.clone()
    residues = [residue for chain in mutant[0] for residue in chain]

    for index, base in mutations:
        residue = residues[index]
        beads = SIMRNA_BEADS[residue.name]
        new_beads = SIMRNA_BEADS[base]
        bead_map = dict(zip(beads, new_beads, strict=True))

        for atom in residue:
            atom.name = bead_map[atom.name]
        residue.name = base

    return mutant


def score_mutants(
    input_structure: Structure, unique_mutations: set[Mutations], engine: Path
) -> dict[Mutations, float | None]:
    energies_by_mutations: dict[Mutations, float | None] = {}
    for mutations in unique_mutations:
        mutant = apply_mutations(input_structure, mutations)
        mutant_energy = score_structure(mutant, engine)
        energies_by_mutations[mutations] = mutant_energy

    return energies_by_mutations
