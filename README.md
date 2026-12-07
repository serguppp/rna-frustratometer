# RNA Frustratometer

Python package for calculating mutational frustration in RNA structures with
SimRNA. The command-line workflow produces contact scores and an interactive
map that links the secondary structure to the 3D model.

## Setup

Run the commands below from the repository root in Linux or a WSL terminal.
The workflow uses Python 3.12, the standalone SimRNA 3.20 Linux package,
and network access to RNAGrainy. The script sends the selected RNA structure
to RNAGrainy for coarse-graining and runs SimRNA locally.

Extract the Linux package so that `~/tools/simrna/` contains the executable
`SimRNA`, the `data/` directory, and `config.dat`.
[Download SimRNA 3.20](https://www.genesilico.pl/index.php/software/simrna).

Create the scoring configuration from the supplied config.

```sh
chmod +x ~/tools/simrna/SimRNA
sed 's/^NUMBER_OF_ITERATIONS[[:space:]].*/NUMBER_OF_ITERATIONS 0/' \
  ~/tools/simrna/config.dat > ~/tools/simrna/config_n0.dat
```

If you already have this project installed in an active virtual environment,
go straight to the analysis step. To install into a new environment with uv,
run the following commands.

```sh
uv sync --locked
source .venv/bin/activate
```

The batch script uses `/dev/shm` for temporary SimRNA files.

## Run an analysis

Start with the included 2GDI structure.

```sh
python -m scripts.run 2GDI
```

Pass one or more PDB IDs to choose the structures to score. For a custom
structure, place the file at `tests/data/<ID>.pdb` with an uppercase ID and
pass that ID to the script. Running with no IDs uses the default panel.
The script continues after a structure fails and lists any failures at the
end. The included 3VRS input has an incomplete 5′ terminal residue and
requires preparation before it can be scored.

Each successful run writes these files under `results/<ID>/`.

| File | Contents |
| --- | --- |
| `<ID>.json` | Per-contact frustration scores, classifications, and run metadata |
| `<ID>.dbn` | SimRNA secondary structure in dot-bracket notation |
| `<ID>.html` | Interactive secondary-structure and 3D maps with absolute and percentile thresholds |

Open the HTML file in a browser. The 3D view loads 3Dmol.js over the network.

## Development

```sh
uv run pre-commit install --hook-type pre-commit --hook-type pre-push
uv run pre-commit run --all-files
uv run pre-commit run --all-files --hook-stage pre-push
uv build
```
