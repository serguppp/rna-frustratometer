from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from gemmi import Structure

from rna_frustratometer.frustration import MutationalFrustration, MutationalWeights, StructureScan

from .structures import (
    load_structure_from_file_path,
)


@dataclass(frozen=True)
class AnalysisResult:
    scan: StructureScan
    frustration: MutationalFrustration


class RNAfrustratometer:
    def __init__(self, input_path: Path) -> None:
        self.input_path = input_path

    def run_mutational(
        self,
        scan_structure: Callable[[Structure], StructureScan],
        weights: MutationalWeights | None = None,
    ) -> AnalysisResult:
        structure = load_structure_from_file_path(self.input_path)
        scan = scan_structure(structure)

        if weights is None:
            weights = MutationalWeights.proportional(scan.rna_sequence)

        frustration = MutationalFrustration.calculate(scan, weights)
        return AnalysisResult(scan, frustration)

    def run_configurational(self) -> None: ...
