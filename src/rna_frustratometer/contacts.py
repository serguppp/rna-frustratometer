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
class Contact:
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
