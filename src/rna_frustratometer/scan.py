from dataclasses import dataclass

from .contacts import ScoredContact


@dataclass
class StructureScan:
    rna_model_id: str
    rna_sequence: str
    native_energy: float
    contacts: list[ScoredContact]
    metadata: dict[str, object]
