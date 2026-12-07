from dataclasses import dataclass
from pathlib import Path

from .frustration import MutationalFrustration, MutationalWeights
from .potentials.simrna import scan_simrna
from .scan import StructureScan
from .settings import SIMRNA_PATH
from .structures import load_structure_from_file_path


@dataclass(frozen=True)
class AnalysisResult:
    scan: StructureScan
    frustration: MutationalFrustration


class RNAfrustratometer:
    def __init__(self, input_path: Path) -> None:
        self.input_path = input_path

    def run_mutational(
        self,
        weights: MutationalWeights | None = None,
        engine_dir: Path = SIMRNA_PATH,
        work_dir: Path | None = None,
        dbn_path: Path | None = None,
        cutoff: float = 9.5,
        model_id: int = 0,
        workers: int = 0,
    ) -> AnalysisResult:
        structure = load_structure_from_file_path(self.input_path)

        scan = scan_simrna(
            structure,
            engine_dir,
            work_dir,
            dbn_path,
            cutoff,
            model_id,
            workers,
        )

        if weights is None:
            weights = MutationalWeights.proportional(scan.rna_sequence)

        frustration = MutationalFrustration.calculate(scan, weights)

        return AnalysisResult(scan, frustration)

    def run_configurational(self) -> None: ...
