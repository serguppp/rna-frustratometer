from time import perf_counter
from typing import cast

from rna_frustratometer.contacts import get_contact_mutations, get_unique_mutations
from rna_frustratometer.pipeline import RNAfrustratometer
from rna_frustratometer.settings import DATA_PATH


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


def main() -> None:
    test()
    frustratometer = RNAfrustratometer(DATA_PATH / "2GDI.pdb")

    result = frustratometer.run_mutational(workers=8)

    print(result.scan.native_energy)
    print(result.frustration)


if __name__ == "__main__":
    main()
