import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from math import isclose, isfinite
from pathlib import Path
from string import ascii_uppercase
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


def _write_simrna_dbn(
    structure: Structure,
    ss_path: Path,
    dbn_path: Path,
) -> None:
    sequences = ["".join(residue.name for residue in chain) for chain in structure[0] if len(chain)]
    lengths = [len(sequence) for sequence in sequences]

    lines = ss_path.read_text(encoding="utf-8").splitlines()
    layers = [line.split() for line in lines if line.strip()]
    if not layers:
        raise ValueError(f"No secondary structure in {ss_path.name}.")

    brackets = [("(", ")"), ("[", "]"), ("{", "}"), ("<", ">")]
    brackets.extend((base, base.lower()) for base in ascii_uppercase)
    if len(layers) > len(brackets):
        raise ValueError("Too many dot-bracket layers.")

    notation = ["."] * sum(lengths)
    for level, layer in enumerate(layers):
        if [len(segment) for segment in layer] != lengths:
            raise ValueError("SimRNA secondary structure does not match the RNA chains.")

        opening, closing = brackets[level]
        depth = 0

        for index, symbol in enumerate("".join(layer)):
            if symbol == ".":
                continue
            if symbol not in "()" or notation[index] != ".":
                raise ValueError("Invalid or overlapping SimRNA dot-bracket pairs.")

            if symbol == "(":
                notation[index] = opening
                depth += 1
            else:
                notation[index] = closing
                depth -= 1
                if depth < 0:
                    raise ValueError("Unbalanced SimRNA dot-bracket notation.")

        if depth != 0:
            raise ValueError("Unbalanced SimRNA dot-bracket notation.")

    segments: list[str] = []
    start = 0
    for length in lengths:
        end = start + length
        segments.append("".join(notation[start:end]))
        start = end

    sequence_line = "&".join(sequences)
    notation_line = "&".join(segments)
    dbn_path.parent.mkdir(parents=True, exist_ok=True)
    dbn_path.write_text(
        f">{structure.name} SimRNA\n{sequence_line}\n{notation_line}\n",
        encoding="utf-8",
    )


def score_structure(
    structure: Structure,
    engine_dir: Path,
    work_dir: Path | None = None,
    dbn_path: Path | None = None,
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

        run = subprocess.run(
            command,
            cwd=work,
            env=dict(os.environ, OMP_NUM_THREADS="1"),
            capture_output=True,
            text=True,
            timeout=120,
        )
        if run.returncode:
            output = "\n".join(
                stream.strip() for stream in (run.stderr, run.stdout) if stream.strip()
            )
            raise RuntimeError(
                f"SimRNA exited with status {run.returncode}.\n"
                f"{output or 'SimRNA produced no diagnostic output.'}"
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

        if dbn_path is not None:
            _write_simrna_dbn(structure, work / "score-000001.ss_detected", dbn_path)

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
    dbn_path: Path | None = None,
) -> dict[Mutations, float | None]:
    try:
        native_energy = score_structure(input_structure, engine_dir, work_dir, dbn_path)
    except RuntimeError as error:
        raise RuntimeError(f"Native structure: {error}") from error
    mutations_energies: dict[Mutations, float | None] = {(): native_energy}
    residue_ids = get_residue_ids(input_structure)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {}
        for mutations in unique_mutations - {()}:
            mutant = apply_mutations(input_structure, mutations)
            future = executor.submit(
                score_structure,
                mutant,
                engine_dir,
                work_dir,
            )
            futures[mutations] = future

        for mutations, future in futures.items():
            try:
                mutations_energies[mutations] = future.result()
            except RuntimeError as error:
                variant = ", ".join(
                    f"{residue_ids[index][0]}:{residue_ids[index][1]}→{base}"
                    for index, base in mutations
                )
                raise RuntimeError(f"Variant {variant}: {error}") from error

    return mutations_energies


def scan_simrna(
    structure: Structure,
    engine_dir: Path,
    work_dir: Path | None = None,
    dbn_path: Path | None = None,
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
        reference, contacts_unique_mutations, workers, engine_dir, work_dir, dbn_path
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
