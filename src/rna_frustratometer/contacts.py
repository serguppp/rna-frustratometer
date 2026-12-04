from dataclasses import dataclass

BASES = "ACGU"
EXPECTED_VARIANTS = {(a, b) for a in BASES for b in BASES}

ResidueId = tuple[str, str]  # Chain and residue ID, e.g. ("A", "15")

ContactIndices = tuple[int, int]  # Indices of two residues, e.g. (0, 1)
Variant = tuple[str, str]  # Target bases, e.g. ("A", "C"), 16 per contact
Mutation = tuple[int, str]  # Residue index and new base, e.g. (0, "G")
Mutations = tuple[Mutation, ...]  # 0-2 mutations required for a given variant

MutationsByVariant = dict[Variant, Mutations]
MutationsByContact = dict[ContactIndices, MutationsByVariant]


@dataclass(frozen=True)
class ScoredContact:
    residue_i: ResidueId
    residue_j: ResidueId
    variant_energies: dict[Variant, float | None]


def get_contact_mutations(
    input_sequence: str, contact: ContactIndices, variant: Variant
) -> Mutations:
    i, j = contact
    a, b = variant
    mutations = []

    if a != input_sequence[i]:
        mutations.append((i, a))

    if b != input_sequence[j]:
        mutations.append((j, b))

    return tuple(sorted(mutations))


def get_contacts_mutations_by_variant(
    input_sequence: str, contacts: list[ContactIndices]
) -> MutationsByContact:
    mutations_by_contact: MutationsByContact = {}
    for contact in contacts:
        mutations_by_variant: MutationsByVariant = {}

        for variant in EXPECTED_VARIANTS:
            mutations_by_variant[variant] = get_contact_mutations(input_sequence, contact, variant)
        mutations_by_contact[contact] = mutations_by_variant

    return mutations_by_contact


def get_unique_mutations_by_contact(
    mutations_by_contact: MutationsByContact,
) -> set[Mutations]:
    unique_mutations: set[Mutations] = set()

    for mutation_by_variant in mutations_by_contact.values():
        unique_mutations.update(mutation_by_variant.values())

    return unique_mutations


def get_variant_energies_by_contact(
    mutations_by_contact: MutationsByContact, energies_by_mutations: dict[Mutations, float | None]
) -> dict[ContactIndices, dict[Variant, float | None]]:
    variant_energies_by_contact: dict[ContactIndices, dict[Variant, float | None]] = {}
    for contact, mutations_by_variant in mutations_by_contact.items():
        contact_energies: dict[Variant, float | None] = {}
        for variant, mutations in mutations_by_variant.items():
            variant_energy = energies_by_mutations[mutations]
            contact_energies[variant] = variant_energy
        variant_energies_by_contact[contact] = contact_energies
    return variant_energies_by_contact


def build_scored_contacts(
    residue_ids: list[ResidueId],
    variant_energies_by_contact: dict[ContactIndices, dict[Variant, float | None]],
) -> list[ScoredContact]:
    scored_contacts: list[ScoredContact] = []
    for (i, j), energies in variant_energies_by_contact.items():
        residue_i = residue_ids[i]
        residue_j = residue_ids[j]
        contact = ScoredContact(residue_i, residue_j, energies)
        scored_contacts.append(contact)

    return scored_contacts
