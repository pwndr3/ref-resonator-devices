# Reference superconducting resonator devices

[![DOI](https://zenodo.org/badge/github/1494361009.svg)](https://doi.org/10.5281/zenodo.25136558)

Python scripts and GDSII layouts accompanying *Reference superconducting resonator devices for comparative materials-related loss characterization*.

| Design | Default frequencies | Layout |
|---|---|---|
| [Quarter-wave](make_designQ.py) | Eight resonators from 4.5 to 7.5 GHz | [quarter-wave.gds](gds/quarter-wave.gds) |
| [Multi-wave](make_designM.py) | 33rd harmonic near 6 GHz | [multi-wave.gds](gds/multi-wave.gds) |

Both designs use a 7.5 mm square chip, a 6 µm trace, 3 µm gaps and a target coupling quality factor near $5 \times 10^3$. Polygons on layer 1 mark material to remove.

## Installation

Tested with Python 3.14.11 and Quantum Metal 0.10.2. Install the [dependencies](requirements.txt) from this directory using pip or your preferred package manager.

```sh
python -m pip install -r requirements.txt
```

Conda is optional. To use it, run `conda env create -f environment.yml` followed by `conda activate ref-resonator-devices` instead.

## Generate layouts

Edit the parameters at the top of each script, then run either command with the same Python installation.

```sh
python make_designQ.py
python make_designM.py
```

Each script replaces its layout in [gds/](gds/) after validation. Change `OUTPUT_FILENAME` to keep a separate copy.

To check the default designs, run `python -m unittest discover -s tests -v` before editing the parameters.

See the [tested parameters](tests/parameters.csv), [citation](CITATION.cff) and [licenses](LICENSE).
