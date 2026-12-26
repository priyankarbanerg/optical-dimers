# Optical Dimers

This repository contains the local Python implementation for simulating and
analysing two coupled optical emitters (an optical dimer). The main workflows
are provided as Jupyter notebooks.

## Project layout

```text
optical_dimers.ipynb       Main simulation and analysis notebook
entanglement.ipynb         Two-photon and entanglement analysis
sys_params.py              Constants and system configuration
system_ops.py              System operators and vector utilities
br_tensor.py               Bloch-Redfield tensor construction
rates.py                   Spectral and transition-rate calculations
analysis.py                Core, emission, and entanglement analyses
metrology.py               Classical and quantum Fisher information
photon_state.py            Wigner-Weisskopf two-photon amplitude calculations
files/dipole_positions/    Dipole-position input data
```

## Requirements

Install the project dependencies in the virtual environment you want to use:

```bash
python -m pip install -r requirements.txt
```

The requirements include the scientific-computing libraries used by the code
and Jupyter/IPython packages for running the notebooks.

## Running the notebooks

The modules use imports such as `from sys_params import ...`. For this reason,
launch Jupyter from the repository root directory:

```bash
jupyter notebook
```

Then open either notebook:

- `optical_dimers.ipynb` for the main optical-dimer calculations
- `entanglement.ipynb` for two-photon density matrices and entanglement analysis 

The notebooks contain the parameter choices, simulation steps, plotting, and
analysis specific to the calculation being run.

## Analysis classes

The analysis classes across `analysis.py`, `metrology.py`, and
`photon_state.py` are:

- `CoreAnalysis`: builds the Liouvillian propagator, initializes the density
  matrix, and prepares state projections.
- `OpticalDimerAnalysis`: calculates directional intensity and delayed second-
  order correlations.
- `EntanglementAnalysis`: calculates unintegrated two-photon density matrices.
- `QuantumMetrologyAnalysis`: computes classical and quantum Fisher
  information for two-photon density matrices via central finite differences.
- `TwoPhotonState`: calculates steady-state Wigner-Weisskopf two-photon
  amplitudes and frequency-integrated two-photon density matrices.

The reusable modules can also be imported from scripts launched in the
repository root:

```python
from analysis import CoreAnalysis, OpticalDimerAnalysis, EntanglementAnalysis, QuantumMetrologyAnalysis
from photon_state import TwoPhotonState
from br_tensor import BlochRedfieldCalculator
from rates import CombinedRates
from sys_params import ConfigParameters, SystemParameters
```

## Input data

Dipole-position configurations are stored in `files/dipole_positions/`. The
available CSV files describe the supported relative dipole orientations,
including horizontal, parallel, opposite, orthogonal, and 45-degree
configurations.
