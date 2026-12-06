# Changelog

## Unreleased

### Added

- Data config: a TOML file listing the building block libraries by key, pointed
  at with `HEALER_DATA_CONFIG`. Start from `data_config.example.toml`.
- `HEALER_WORKERS_PER_JOB` — processes each web job uses for synthesis.
- `HEALER_HOST`, `HEALER_PORT` and `FRONTEND_PORT` for docker compose.
- Documentation site at <https://eneskelestemur.github.io/healer/>.

### Changed

- **`HEALER_DATA_DIR` is replaced by `HEALER_DATA_CONFIG`.** Libraries are listed
  in the data config instead of being discovered by scanning a directory, and the
  named sources (`US_stock` and the rest) come from it.
- Server limits are enforced on the API, not only in the web form. Values over a
  cap are clamped.
- Any server limit except the similarity range can be set to `-1` to disable it.
- In server mode `bb_source` must be a library key; paths are rejected.
- `/api/info/building-blocks` returns keys and labels instead of file paths.
- The `web` extra requires Pydantic 2.
- Python 3.14 is not supported: `baybe[chem]` needs `scikit-fingerprints`, which
  excludes it. `requires-python` is now `>=3.11,<3.14`.
- The job status `CANCELLED` is now `CANCELED`, and the cancel endpoint returns
  `canceled`.

### Fixed

- `test` resolved against the data directory, so it broke once one was set.
- `HEALER_LIMIT_MAX_BBS=-1` replaced a requested `max_bbs_per_frag` with `-1`,
  silently switching to similarity matching.
- Web form inputs were capped at `-1` when a limit was disabled.
- `GeneticAlgorithmOptimizer` discarded its best combination between
  generations with pygad >= 3.4, which also made its results worse.

### Removed

- `web_client/Dockerfile`, unused.
- `_build_bb_paths`, replaced by `load_libraries`.

## 0.2.1

First release since 0.1.6. Version 0.2.0 was tagged but never published.

### Added

- Guided enumeration: steer the search with a scoring function through a genetic
  algorithm or Bayesian optimizer. Install with `pip install 'mol-healer[opt]'`.
  See [Guided Enumeration](docs/guided-enumeration.md).
- `BBID` result columns carrying the catalog identifier of each building block,
  read from the `id`, `catalog_id`, or `molport id` SDF property.
- `Molport_Fast_Delivery` named building block source.
- Configurable logging: `configure_logging()` and the `HEALER_LOG_LEVEL`
  environment variable. Progress bars are now controlled separately through
  `show_progress`.
- `max_retro_nodes`, a node budget for the retrosynthesis tree.
- Web interface: building block libraries show their size, jobs report the stage
  they are in, and finished runs report molecule count and elapsed time.
- Documentation under [docs/](docs/README.md) and a demo notebook.

### Changed

- `get_results()` keeps one row per distinct route, so the same product can
  appear more than once with different building blocks or reactions. Scripts
  that assumed unique products will see more rows.
- `verbose` is deprecated in favor of `show_progress`.

### Fixed

- Building block preprocessing recorded every reaction for every block.
  **Libraries processed with an earlier version must be re-run through
  `preprocess-bb`** — until then, reaction matching is wrong.
- Importing `healer` now applies the RDKit patch, so the documented quick start
  works without an extra import.
- `enumerate()` can be called repeatedly on `SiteHEALER` and `FragmentHEALER`.
- `SiteHEALER` no longer mutates the query molecule passed to it, and no longer
  shares one rules dictionary across instances.
- An unparsable reaction template is reported and skipped instead of stopping
  the whole library from loading.
