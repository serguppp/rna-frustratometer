from dataclasses import dataclass

BASES = "ACGU"
EXPECTED_VARIANTS = {(a, b) for a in BASES for b in BASES}

ResidueId = tuple[str, str]  # Chain and residue ID, e.g. ("A", "15")

ContactIndices = tuple[int, int]  # Indices of two residues, e.g. (0, 1)
Variant = tuple[str, str]  # Target bases, e.g. ("A", "C"), 16 per contact
Mutation = tuple[int, str]  # Residue index and new base, e.g. (0, "G")
Mutations = tuple[Mutation, ...]  # 0-2 mutations required for a given variant

VariantMutations = dict[Variant, Mutations]
ContactMutations = dict[ContactIndices, VariantMutations]


@dataclass(frozen=True)
class ScoredContact:
    residue_i: ResidueId
    residue_j: ResidueId
    variant_energies: dict[Variant, float | None]


def find_mutations(input_sequence: str, contact: ContactIndices, variant: Variant) -> Mutations:
    """
    Find mutations (residue indexes and new bases) for single contact
    """
    i, j = contact
    a, b = variant
    mutations = []

    if a != input_sequence[i]:
        mutations.append((i, a))

    if b != input_sequence[j]:
        mutations.append((j, b))

    return tuple(sorted(mutations))


def get_contact_mutations(input_sequence: str, contacts: list[ContactIndices]) -> ContactMutations:
    """
    Find all mutations data in all contacts for all 16 variants
    """
    contact_mutations: ContactMutations = {}
    for contact in contacts:
        variant_mutations: VariantMutations = {}
        for variant in EXPECTED_VARIANTS:
            variant_mutations[variant] = find_mutations(input_sequence, contact, variant)
        contact_mutations[contact] = variant_mutations

    return contact_mutations


def get_unique_mutations(contact_mutations: ContactMutations) -> set[Mutations]:
    """
    Find unique mutations within contact mutations to prevent generating same structures
    """
    unique_mutations: set[Mutations] = set()

    for variant_mutations in contact_mutations.values():
        unique_mutations.update(variant_mutations.values())

    return unique_mutations


def get_contact_variant_energies(
    contact_mutations: ContactMutations, mutations_energies: dict[Mutations, float | None]
) -> dict[ContactIndices, dict[Variant, float | None]]:
    """
    Get energies for all variants in contact
    """
    contact_variant_energies: dict[ContactIndices, dict[Variant, float | None]] = {}
    for contact, variant_mutations in contact_mutations.items():
        variant_energies: dict[Variant, float | None] = {}
        for variant, mutations in variant_mutations.items():
            variant_energy = mutations_energies[mutations]
            variant_energies[variant] = variant_energy
        contact_variant_energies[contact] = variant_energies
    return contact_variant_energies


def build_scored_contacts(
    residue_ids: list[ResidueId],
    contact_variant_energies: dict[ContactIndices, dict[Variant, float | None]],
) -> list[ScoredContact]:
    scored_contacts: list[ScoredContact] = []
    for (i, j), energies in contact_variant_energies.items():
        residue_i = residue_ids[i]
        residue_j = residue_ids[j]
        contact = ScoredContact(residue_i, residue_j, energies)
        scored_contacts.append(contact)

    return scored_contacts
