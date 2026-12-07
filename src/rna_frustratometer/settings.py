from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS_PATH = ROOT / "results/"
DATA_PATH = ROOT / "tests/data/"
SIMRNA_PATH = ROOT / "tools/simrna"

LINUX_SIMRNA_PATH = Path.home() / "tools" / "simrna"
WORK_DIR = Path("/dev/shm")
