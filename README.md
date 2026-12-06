<p align="center">
  <img src="assets/healer_logo.png" alt="HEALER Logo" width="400"/>
</p>

<h1 align="center">HEALER</h1>
<h3 align="center">Hit Expansion to Advanced Leads Using Enumerated Reactions</h3>

<p align="center">
  <a href="https://healer.mml.unc.edu">Web Server</a> •
  <a href="https://eneskelestemur.github.io/healer/installation/">Installation</a> •
  <a href="https://eneskelestemur.github.io/healer/quickstart/">Quick Start</a> •
  <a href="https://eneskelestemur.github.io/healer/">Documentation</a> •
  <a href="notebooks/healer_demo.ipynb">Demo</a> •
  <a href="#citation">Citation</a>
</p>

---

HEALER generates synthetically accessible molecular analogs by combining
retrosynthetic fragmentation with commercially available building blocks and
validated reaction templates. It bridges the gap between computational design and
laboratory synthesis.

## Features

- **Molecule HEALER** — retrosynthetically fragment a molecule and re-enumerate with similar building blocks
- **Fragment HEALER** — enumerate from pre-fragmented molecules
- **Site HEALER** — targeted enumeration at specific reactive sites with property filters
- **Guided enumeration** — steer the search with beam search, genetic algorithms, or Bayesian optimization
- **Synthetically accessible** — every product comes from a validated reaction template
- **Flexible** — works with any building block library in SDF format

## Installation

```bash
pip install mol-healer
```

Optional extras: `mol-healer[web]` for the browser interface, `mol-healer[opt]`
for guided enumeration. See [Installation](https://eneskelestemur.github.io/healer/installation/).

## Quick Start

```python
from healer import MoleculeHEALER

healer = MoleculeHEALER(
    bb_source='test',                              # bundled 100-BB test set
    reaction_tags=['amide coupling', 'N-arylation'],
    sim_threshold=0.5,
)

healer.set_query_mol("CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O", n_compositions=10)
healer.enumerate(max_evals_per_comp=500)

results = healer.get_results(calc_similarity=True, calc_properties=True)
print(f"Generated {len(results)} analogs")
```

```bash
healer molecule "CCO" --bb-source test -o results.csv
```

Production runs need a real building block library — see
[Building Blocks](https://eneskelestemur.github.io/healer/building-blocks/).

## Documentation

Full documentation: <https://eneskelestemur.github.io/healer/>

| Guide | |
|-------|---|
| [Installation](https://eneskelestemur.github.io/healer/installation/) | Package, extras, console scripts |
| [Building Blocks](https://eneskelestemur.github.io/healer/building-blocks/) | Downloading, preprocessing, selecting libraries |
| [Quick Start](https://eneskelestemur.github.io/healer/quickstart/) | A first enumeration |
| [HEALER Classes](https://eneskelestemur.github.io/healer/healer-classes/) | The three modes and their parameters |
| [Guided Enumeration](https://eneskelestemur.github.io/healer/guided-enumeration/) | Optimizing toward an objective |
| [Results](https://eneskelestemur.github.io/healer/results/) | Output columns and properties |
| [Logging & Progress](https://eneskelestemur.github.io/healer/logging/) | Log levels and progress bars |
| [Command Line](https://eneskelestemur.github.io/healer/cli/) | The `healer` CLI |
| [Web Interface](https://eneskelestemur.github.io/healer/web-interface/) | `healer-ui` and server mode |
| [Reactions](https://eneskelestemur.github.io/healer/reactions/) | Reaction library and contributing templates |
| [Architecture](https://eneskelestemur.github.io/healer/architecture/) | How the pieces fit together |

[`notebooks/healer_demo.ipynb`](notebooks/healer_demo.ipynb) walks through the
Python API with visualizations. Release notes are in
[`CHANGELOG.md`](CHANGELOG.md).

## Contributing

Reaction templates are welcome — see [Reactions](https://eneskelestemur.github.io/healer/reactions/#contributing)
for the entry format, then open an
[issue](https://github.com/eneskelestemur/healer/issues).

For code contributions:

```bash
git clone https://github.com/eneskelestemur/healer.git
cd healer
pip install -e '.[dev,web,opt]'
pytest
```

## Citation

If you use HEALER in your research, please cite:

```bibtex
@article{kelestemur2026healer,
  title={HEALER (Hit Expansion to Advanced Leads using Enumerated Reactions): A new Method and Computational Tool for Hit to Lead Optimization},
  author={Kelestemur, Enes and Muratov, Eugene N and Zakharov, Alexey V and Tropsha, Alexander},
  year={2026}
}
```

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.

## Acknowledgments

- Reaction template formats mainly adapted from [datamol](https://github.com/datamol-io/datamol)
- Building block preprocessing inspired by retrosynthesis literature
- [Ketcher](https://github.com/epam/ketcher) for molecular drawing
