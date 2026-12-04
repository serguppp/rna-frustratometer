from rna_frustratometer.contacts import (
    get_contacts_mutations_by_variant,
    get_unique_mutations_by_contact,
)


def main() -> None:
    sequence = "ACGU"
    contacts = [(0, 1), (0, 2), (1, 2), (1, 3)]
    mutations = get_contacts_mutations_by_variant(sequence, contacts)
    count = 0
    for variants in mutations.values():
        count += len(variants)
    print(count)

    unique = get_unique_mutations_by_contact(mutations)
    print(len(unique))


if __name__ == "__main__":
    main()
