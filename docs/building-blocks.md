# Building Blocks

HEALER assembles products from a library of purchasable building blocks. Any SDF
file works once it has been preprocessed.

## Preprocessing

Raw SDF files must be annotated before use. Preprocessing removes salts and small
disconnected fragments, then records which reaction templates each building block
can serve and at which reactant position.

```bash
preprocess-bb ~/Downloads/Enamine_BBs.zip -o ~/.healer/buildingblocks/ --verbose
```

| Option | Description |
|--------|-------------|
| `input_file` | SDF or ZIP to process |
| `-o`, `--output-dir` | Output directory (defaults to the input's directory) |
| `-w`, `--workers` | Worker processes, `-1` for all cores (default: 1) |
| `-v`, `--verbose` | Verbose output |

The result is written alongside the input with a `_processed` suffix. Only
processed files can be used as a `bb_source`.

## Data config

HEALER finds your libraries through a data config: a TOML file with one table
per library. Copy
[`data_config.example.toml`](https://github.com/eneskelestemur/healer/blob/main/data_config.example.toml)
from the repository, edit it, and point `HEALER_DATA_CONFIG` at it:

```bash
export HEALER_DATA_CONFIG=~/.healer/data_config.toml
```

```toml
[US_stock]
label = "Enamine US Stock"
path = "Enamine_Rush-Delivery_Building_Blocks-US/*_processed.sdf"

[my_library]
label = "In-house Library"
path = "/data/libraries/my_library_processed.sdf"
```

The table name is the key you pass as `bb_source`, in Python, on the command
line, and through the web API. `path` is required and resolves against the
folder holding the config when relative; a glob picks the most recently modified
match, so a dated download needs no renaming. `label` is the name shown in the
web interface and defaults to the key.

The example config defines `US_stock`, `EU_stock`, `Global_stock` and
`Molport_Fast_Delivery` with the folder names the vendors' downloads unpack to.
Catalogs are available from
[Enamine](https://enamine.net/building-blocks/building-blocks-catalog) and
[Molport](https://www.molport.com/shop/fast-delivery-bb).

The bundled 100-compound set is always available as `test`, with or without a
config. Without one, it is the only library.

`HEALER_DATA_DIR` from earlier releases is no longer read; HEALER warns if it is
set without `HEALER_DATA_CONFIG`.

## Custom libraries

A library does not need a config entry. Pass a path instead of a key:

```python
from healer import MoleculeHEALER

h = MoleculeHEALER(bb_source='/path/to/my_library_processed.sdf')
```

Relative paths resolve against the working directory, and glob patterns are
accepted.

SDF properties are picked up by name. The first of `id`, `catalog_id` or
`molport id` present — matched case-insensitively — is reported in the `BBID`
result columns, and a `URL` field in the `URL` columns. Both are empty when
absent.

## Sharing a library across instances

Libraries are cached per resolved path, so several HEALERs with the same
`bb_source` share one copy:

```python
from healer import MoleculeHEALER, SiteHEALER, get_repository

repo = get_repository('US_stock')
repo.load()

mol_healer  = MoleculeHEALER(bb_repository=repo)
site_healer = SiteHEALER(bb_repository=repo)
```

`clear_repository_cache()` releases the memory when you are done.

## Memory

The whole library is loaded into memory with a fingerprint per building block.
Budget roughly 1–2 GB per million building blocks; on a constrained machine use
a stock subset rather than the full catalog.
