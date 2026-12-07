import json
import sys
from argparse import ArgumentParser
from dataclasses import asdict
from subprocess import TimeoutExpired
from time import perf_counter
from typing import cast

from requests import RequestException

from rna_frustratometer.analysis.analysis import visualize_frustration
from rna_frustratometer.contacts import get_contact_mutations, get_unique_mutations
from rna_frustratometer.pipeline import RNAfrustratometer
from rna_frustratometer.settings import DATA_PATH, LINUX_SIMRNA_PATH, RESULTS_PATH, WORK_DIR


def test() -> None:
    sequence = "ACGU"
    contacts = [(0, 1), (0, 2), (1, 2), (1, 3)]
    mutations = get_contact_mutations(sequence, contacts)
    count = 0
    for variants in mutations.values():
        count += len(variants)
    print(count)

    unique = get_unique_mutations(mutations)
    print(len(unique))


def benchmark() -> None:
    frustratometer = RNAfrustratometer(DATA_PATH / "1RNA.pdb")

    baseline = None

    for workers in [1, 2, 4, 8, 16]:
        start = perf_counter()

        result = frustratometer.run_mutational(workers=workers)

        elapsed = perf_counter() - start
        engine_calls = cast(int, result.scan.metadata["engine_calls"])

        if baseline is None:
            baseline = elapsed

        print(
            f"Workers: {workers:2} | "
            f"Time: {elapsed:.2f} s | "
            f"Scores/s: {engine_calls / elapsed:.2f} | "
            f"Speedup: {baseline / elapsed:.2f}x"
        )


def main() -> int:
    parser = ArgumentParser()
    parser.add_argument("ids", nargs="*", help="PDB IDs to score instead of the default panel")
    args = parser.parse_args()
    ids = args.ids or ["1EHZ", "1Y26", "1Y27", "2GDI", "3VRS", "3ZD5", "8F4O", "3IQP", "3IQR"]
    failed = []
    for pdb_id in ids:
        pdb_id = pdb_id.upper()
        structure_path = DATA_PATH / f"{pdb_id}.pdb"
        result_dir = RESULTS_PATH / pdb_id
        result_path = result_dir / f"{pdb_id}.json"
        html_path = result_dir / f"{pdb_id}.html"
        dbn_path = result_dir / f"{pdb_id}.dbn"
        print(f"Scoring {pdb_id}", flush=True)

        try:
            result = RNAfrustratometer(structure_path).run_mutational(
                engine_dir=LINUX_SIMRNA_PATH,
                work_dir=WORK_DIR,
                dbn_path=dbn_path,
                workers=8,
            )
        except (OSError, RequestException, RuntimeError, TimeoutExpired, ValueError) as error:
            print(f"{pdb_id}: {error}", file=sys.stderr, flush=True)
            failed.append(pdb_id)
            continue

        output = {
            "rna_model_id": result.scan.rna_model_id,
            "rna_sequence": result.scan.rna_sequence,
            "native_energy": result.scan.native_energy,
            "metadata": result.scan.metadata,
            "classification_thresholds": f"{result.frustration.low_threshold} --- {result.frustration.high_threshold}",
            "weights": {
                a + b: weight
                for (a, b), weight in result.frustration.weights.variant_weights.items()
            },
            "contact_frustrations": [
                asdict(contact) for contact in result.frustration.contact_frustrations
            ],
        }

        result_path.write_text(
            json.dumps(output, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        print(f"Saved in {result_path}")

        try:
            visualize_frustration(
                result=result_path,
                structure_path=structure_path,
                dbn_path=dbn_path,
                html_path=html_path,
                thresholds=(-1.0, 1.0),
            )
        except (OSError, RuntimeError, ValueError) as error:
            print(f"{pdb_id} visualization: {error}", file=sys.stderr, flush=True)
            failed.append(pdb_id)

    if failed:
        print(f"Failed: {', '.join(failed)}", file=sys.stderr)
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
