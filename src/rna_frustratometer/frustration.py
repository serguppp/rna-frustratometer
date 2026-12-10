from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from enum import StrEnum
from math import fsum, sqrt

from .contacts import BASES, EXPECTED_VARIANTS, ResidueId, Variant
from .scan import StructureScan

SIMRNA_LOW_THRESHOLD = -1.0
SIMRNA_HIGH_THRESHOLD = 1.0


class FrustrationClass(StrEnum):
    HIGHLY_FRUSTRATED = "highly_frustrated"
    NEUTRAL = "neutral"
    MINIMALLY_FRUSTRATED = "minimally_frustrated"
    UNDEFINED = "undefined"


@dataclass(frozen=True)
class ContactFrustration:
    residue_i: ResidueId
    residue_j: ResidueId
    energy_gap: float | None
    frustration: float | None
    classification: FrustrationClass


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
    low_threshold: float
    high_threshold: float

    @classmethod
    def calculate(
        cls,
        structure_scan: StructureScan,
        weights: MutationalWeights,
        low_threshold: float = SIMRNA_LOW_THRESHOLD,
        high_threshold: float = SIMRNA_HIGH_THRESHOLD,
    ) -> MutationalFrustration:
        contact_frustrations: list[ContactFrustration] = []
        for contact in structure_scan.contacts:
            score = cls._score_contact(
                contact.variant_energies, structure_scan.native_energy, weights
            )
            energy_gap, frustration = score if score is not None else (None, None)

            frustration_classification = cls.classify(frustration, low_threshold, high_threshold)
            contact_frustration = ContactFrustration(
                contact.residue_i,
                contact.residue_j,
                energy_gap,
                frustration,
                frustration_classification,
            )
            contact_frustrations.append(contact_frustration)
        return cls(weights, contact_frustrations, low_threshold, high_threshold)

    @staticmethod
    def classify(
        frustration: float | None,
        low_threshold: float,
        high_threshold: float,
    ) -> FrustrationClass:
        if frustration is None:
            return FrustrationClass.UNDEFINED

        if frustration <= low_threshold:
            return FrustrationClass.HIGHLY_FRUSTRATED

        if frustration >= high_threshold:
            return FrustrationClass.MINIMALLY_FRUSTRATED

        return FrustrationClass.NEUTRAL

    @staticmethod
    def _score_contact(
        energies: dict[Variant, float | None], native_energy: float, weights: MutationalWeights
    ) -> tuple[float, float] | tuple[float, None] | None:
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

        energy_gap = mean_energy - native_energy

        variance = fsum(
            weights[variant] * (energy - mean_energy) ** 2
            for variant, energy in variant_energies.items()
        )
        standard_deviation = sqrt(variance)

        if standard_deviation == 0:
            return (energy_gap, None)

        frustration = energy_gap / standard_deviation

        return (energy_gap, frustration)
