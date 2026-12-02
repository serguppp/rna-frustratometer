from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from math import fsum, sqrt

BASES = "ACGU"
EXPECTED_VARIANTS = {(a, b) for a in BASES for b in BASES}

ResidueId = tuple[str, str]  # chain, residue id
Variant = tuple[str, str]


@dataclass(frozen=True)
class ContactFrustration:
    residue_i: ResidueId
    residue_j: ResidueId
    frustration: float | None


@dataclass(frozen=True)
class Contact:
    residue_i: ResidueId
    residue_j: ResidueId
    variant_energies: dict[Variant, float | None]


@dataclass
class StructureScan:
    rna_model_id: str
    rna_sequence: str
    native_energy: float
    contacts: list[Contact]
    metadata: dict[str, object]


@dataclass(frozen=True)
class MutationalWeights:
    variant_weights: dict[Variant, float]

    def __str__(self) -> str:
        return str(self.variant_weights)

    def __getitem__(self, variant: Variant) -> float:
        return self.variant_weights[variant]

    @classmethod
    def uniform(cls) -> MutationalWeights:
        variant_weights: dict[Variant, float] = {}
        for a in BASES:
            for b in BASES:
                variant_weights[(a, b)] = 1 / 16
        return cls(variant_weights=variant_weights)

    @classmethod
    def proportional(cls, sequence: str) -> MutationalWeights:
        sequence = sequence.strip().upper()
        variant_weights: dict[Variant, float] = {}
        counts = Counter(sequence)
        probabilities: dict[str, float] = {}
        for base in BASES:
            probabilities[base] = counts[base] / len(sequence)

        for a in BASES:
            for b in BASES:
                variant_weights[(a, b)] = probabilities[a] * probabilities[b]

        return cls(variant_weights=variant_weights)


@dataclass
class MutationalFrustration:
    weights: MutationalWeights
    contact_frustrations: list[ContactFrustration]

    @classmethod
    def calculate(
        cls, structure_scan: StructureScan, weights: MutationalWeights
    ) -> MutationalFrustration:
        contact_frustrations: list[ContactFrustration] = []
        for contact in structure_scan.contacts:
            frustration = cls._score_contact(
                contact.variant_energies, structure_scan.native_energy, weights
            )
            contact_frustration = ContactFrustration(
                contact.residue_i, contact.residue_j, frustration
            )
            contact_frustrations.append(contact_frustration)
        return cls(weights, contact_frustrations)

    @staticmethod
    def _score_contact(
        energies: dict[Variant, float | None], native_energy: float, weights: MutationalWeights
    ) -> float | None:
        if energies.keys() != EXPECTED_VARIANTS:
            raise ValueError("Expected all 16 A/C/G/U variants.")
        variant_energies: dict[Variant, float] = {}
        for variant, energy in energies.items():
            if energy is None:
                return None
            variant_energies[variant] = energy

        mean_energy = fsum(
            weights[variant] * energy for variant, energy in variant_energies.items()
        )

        variance = fsum(
            weights[variant] * (energy - mean_energy) ** 2
            for variant, energy in variant_energies.items()
        )
        standard_deviation = sqrt(variance)

        if standard_deviation == 0:
            return None

        return (mean_energy - native_energy) / standard_deviation
