import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from math import isclose, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

from gemmi import Structure

from ..contacts import (
    Mutations,
    build_scored_contacts,
    get_contact_mutations,
    get_contact_variant_energies,
    get_unique_mutations,
)
from ..scan import StructureScan
from ..structures import (
    get_base_positions,
    get_contact_indices,
    get_residue_ids,
    get_sequence,
    prepare_structure,
)

SIMRNA_BEADS = {
    "A": ("P", "C4'", "N9", "C2", "C6"),
    "G": ("P", "C4'", "N9", "C2", "C6"),
    "C": ("P", "C4'", "N1", "C2", "C4"),
    "U": ("P", "C4'", "N1", "C2", "C4"),
}


def score_structure(
    structure: Structure,
    engine_dir: Path,
    work_dir: Path | None = None,
) -> float:
    simrna_path = engine_dir.resolve()

    executable = simrna_path / "SimRNA"
    config = simrna_path / "config_n0.dat"
    data = simrna_path / "data"

    with TemporaryDirectory(dir=work_dir) as directory:
        work = Path(directory)

        (work / "data").symlink_to(data, target_is_directory=True)

        structure.write_pdb(str(work / "input.pdb"))

        command = [
            str(executable),
            "-p",
            "input.pdb",
            "-c",
            str(config),
            "-n",
            "0",
            "-R",
            "1",
            "-o",
            "score",
        ]

        subprocess.run(
            command,
            cwd=work,
            env=dict(os.environ, OMP_NUM_THREADS="1"),
            capture_output=True,
            text=True,
            timeout=120,
            check=True,
        )

        lines = (work / "score.trafl").read_text().splitlines()

        if len(lines) != 2 or len(lines[0].split()) != 5:
            raise ValueError("Unexpected SimRNA trajectory format.")

        header = lines[0].split()

        energy_with_restraints = float(header[2])
        energy = float(header[3])

        if not isfinite(energy):
            raise ValueError("Invalid SimRNA energy.")

        if not isclose(
            energy_with_restraints,
            energy,
            rel_tol=0.0,
            abs_tol=1e-5,
        ):
            raise ValueError("Unexpected restraint energy.")

        return energy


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
    input_structure: Structure,
    unique_mutations: set[Mutations],
    workers: int,
    engine_dir: Path,
    work_dir: Path | None = None,
) -> dict[Mutations, float | None]:
    mutations_energies: dict[Mutations, float | None] = {}
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {}
        for mutations in unique_mutations:
            mutant = apply_mutations(input_structure, mutations)
            future = executor.submit(score_structure, mutant, engine_dir, work_dir)
            futures[mutations] = future

        for mutations, future in futures.items():
            mutations_energies[mutations] = future.result()

    return mutations_energies


def scan_simrna(
    structure: Structure,
    engine_dir: Path,
    work_dir: Path | None = None,
    cutoff: float = 9.5,
    model_id: int = 0,
    workers: int = 4,
) -> StructureScan:
    reference = prepare_structure(structure, coarse_model="SimModel", model_id=model_id)

    sequence = get_sequence(reference)
    residue_ids = get_residue_ids(reference)
    n1_n9_positions = get_base_positions(reference)
    contacts = get_contact_indices(n1_n9_positions, cutoff)

    contact_mutations = get_contact_mutations(sequence, contacts)
    contacts_unique_mutations = get_unique_mutations(contact_mutations)
    contacts_unique_mutations.add(())

    mutations_energies = score_mutants(
        reference,
        contacts_unique_mutations,
        workers,
        engine_dir,
        work_dir,
    )
    native_energy = mutations_energies[()]
    if native_energy is None:
        raise ValueError("Failed to calculate native energy.")
    contact_variant_energies = get_contact_variant_energies(contact_mutations, mutations_energies)

    scored_contacts = build_scored_contacts(residue_ids, contact_variant_energies)

    return StructureScan(
        rna_model_id=structure.name,
        rna_sequence=sequence,
        native_energy=native_energy,
        contacts=scored_contacts,
        metadata={
            "engine": "SimRNA",
            "model_id": model_id,
            "mutation_protocol": "renamed beads",
            "contact_definition": "N1_N9",
            "contact_cutoff_angstrom": cutoff,
            "engine_calls": len(contacts_unique_mutations),
            "workers": workers,
        },
    )
