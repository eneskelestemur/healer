# Installation

Requires Python 3.11, 3.12 or 3.13.

## From PyPI

```bash
pip install mol-healer
```

## From source

```bash
git clone https://github.com/eneskelestemur/healer.git
cd healer
pip install -e .
```

RDKit installs from PyPI on all common platforms. With conda instead:

```bash
conda create -n healer python=3.12 -c conda-forge rdkit
conda activate healer
pip install -e .
```

## Optional extras

| Extra | Install | Adds |
|-------|---------|------|
| `web` | `pip install 'mol-healer[web]'` | FastAPI/Celery web interface (`healer-ui`) |
| `opt` | `pip install 'mol-healer[opt]'` | PyGAD and BayBE for [guided enumeration](guided-enumeration.md) |
| `dev` | `pip install 'mol-healer[dev]'` | pytest, coverage, ruff |

Extras combine: `pip install 'mol-healer[web,opt]'`.

## Verifying the installation

A 100-compound building block set ships with the package, so this runs without
downloading anything:

```python
from healer import MoleculeHEALER

h = MoleculeHEALER(bb_source='test')
```

Real work needs a full library — see [Building Blocks](building-blocks.md).

## Console scripts

| Command | Purpose |
|---------|---------|
| `healer` | [Command line enumeration](cli.md) |
| `healer-ui` | [Web interface](web-interface.md) (requires the `web` extra) |
| `preprocess-bb` | [Building block preprocessing](building-blocks.md) |
