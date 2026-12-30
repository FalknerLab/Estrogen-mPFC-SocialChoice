This repository contains the main analysis pipeline and a small demo dataset supporting the figures in the manuscript:

### Estrogen remodels large-scale cortical dynamics to promote behavioral persistence
Meenakshi M. Asokan, Alissa Le, Dexter Tsin, Lucy Sirrs, Madeline Cramer, Stefan N. Oline, Forrest D. Rogers, Annegret L. Falkner.

---

## Quick start

1. Install MATLAB R2022b or newer with the Statistics and Machine Learning Toolbox.
2. Open any `*_template.m` in this folder and press Run.

The script finds its own demo input, runs, and writes a figure and a `.mat` of results
into `demo_output/`.

Two scripts need one extra step each, both optional:

- `UMAP_density_map_and_clusters_template.m` needs the third-party `run_umap` package
  on the MATLAB path (see **Installation**). It is the only MATLAB dependency not
  bundled here.
- `fit_hmm.py` needs Python. It is not required to run anything else, the fit it
  produces ships precomputed. See **Installing Python** if you want to reproduce it.

---

## System requirements

No part of this folder needs a GPU, a cluster, or more than a few hundred MB of RAM.
The demo inputs are small; the largest single array any script holds is the UMAP
feature matrix at roughly 26 MB.

### Minimum

- **MATLAB R2022b or newer.** Older releases will probably work but they are untested.
- **~8 GB RAM** is comfortable. The demo does not stress memory.
- **~200 MB of disk** for the folder, plus ~250 MB if you create the Python environment.
- **An internet connection on the first UMAP run only** (see below).

---

## Software dependencies

### MATLAB

| Dependency | Version used | Required by | Bundled here? |
|---|---|---|---|
| MATLAB | R2022b (9.13) | all `*_template.m` | — |
| Statistics and Machine Learning Toolbox | 12.4 | 4 of 9 templates (below) | — |
| Curve Fitting Toolbox | — | UMAP only, via `run_umap` | — |
| `cbrewer` | File Exchange | 6 templates | **yes**, `utils/cbrewer` |
| `magma` | File Exchange | UMAP, HMM | **yes**, `utils/magma` |
| `run_umap` (UMAP for MATLAB) | `UMAP.m` reports 2.2 | UMAP only | **no** — install separately |
| helper functions | — | LDA, UMAP | **yes**, `utils/` |

Every template adds the `utils/` subfolders it needs to the MATLAB path itself. 
There is nothing to configure: the bundled dependencies work from a
fresh MATLAB with a default path.

### Python

Needed only by `fit_hmm.py`.

| Dependency | Version used |
|---|---|
| Python | 3.11.4 |
| numpy | 2.4.6 |
| scipy | 1.17.1 |
| h5py | 3.16.0 |
| Cython | 3.3.2 |
| wheel | (build only) |
| `ssm` | lindermanlab/ssm @ `eb6c8aa` |

`ssm` provides the forward–backward pass, the transition updates and the HMM container;
`fit_hmm.py` adds the emission class, the chain entry from state 1 and the stopping rule. 
No plotting library is needed — `fit_hmm.py` writes an `.h5` and prints diagnostics; all
figures are drawn in MATLAB.

---

## Installation

### MATLAB

Install MATLAB and the Statistics and Machine Learning Toolbox from MathWorks in the
usual way. Then download or clone this folder; nothing needs to be compiled, added to
the path by hand, or configured.

#### `run_umap` (only for the UMAP template)

Download **"Uniform Manifold Approximation and Projection (UMAP)"** from the MATLAB File
Exchange (Meehan, Meehan & Moore; Herzenberg Lab, Stanford; BSD 3-clause) and add its
folder to the MATLAB path:

> **`run_umap` needs the Curve Fitting Toolbox**, in addition to the Statistics and
> Machine Learning Toolbox. That requirement comes from `run_umap` itself — no code in
> this folder calls the Curve Fitting Toolbox — so it applies only if you intend to run
> the UMAP template. Every other script here is unaffected.


### Installing Python

Only needed for the HMM fit. These instructions assume Windows and no existing Python.

**1. Install Python.** Go to python.org → Downloads → Windows, and get the Python 3.11
64-bit installer. In the installer, tick **"Install the py launcher"**.

**2. Check it worked.** Open PowerShell and run:

```powershell
py -V
```
You should see `Python 3.11.x`.

**3. Go to this folder.**

```powershell
cd <path to>\Manuscript1_Code_Templates
```

**4. Create a virtual environment.** A *virtual environment* is a folder holding a
private copy of Python and its packages, so this project cannot disturb anything else on
the machine. Creating it here keeps every later command short:

```powershell
py -m venv .venv
```

**5. Install the packages.**

```powershell
.venv\Scripts\python.exe -m pip install numpy scipy cython wheel h5py
```

```powershell
.venv\Scripts\python.exe -m pip install --no-build-isolation "ssm @ https://github.com/lindermanlab/ssm/archive/eb6c8aa33e5311d3564075807dec340759dd8081.zip"
```

#### Running `fit_hmm.py`

```powershell
.venv\Scripts\python.exe fit_hmm.py --h5 demo_data\demo_hmm_spikes.h5 --seed-list 43 --out demo_data\demo_hmm_fit.h5
```

Command-line options:

| Option | Default | Meaning |
|---|---|---|
| `--h5 PATH` | none | session file to fit; without it, a session is simulated |
| `-K` | 4 | number of states (at least 2) |
| `--seeds` | 5 | number of random starts, seeds 0…n−1 |
| `--seed-list` | none | explicit EM seeds, comma separated, instead of `--seeds` |
| `--out PATH` | none | write the best fit to this `.h5` |

---

## Contents

**`UMAP_density_map_and_clusters_template.m`**
Behavioral features embedded in a 2D UMAP manifold, either fitting a fresh embedding or
projecting into an existing template manifold so that embeddings are comparable across
subjects and sessions, with a smoothed occupancy map over the manifold and the
boundaries of the DBSCAN behavioral clusters overlaid.

**`fit_hmm.py`**
Hidden Markov model fit to binned population spiking, giving the emission and transition
matrices, the posterior over states, and the state sequence the scripts below rely on.
Python; everything else in this folder is MATLAB.

**`HMM_neural_states_template.m`**
Reads a fit written by `fit_hmm.py` and draws it: the admissible state sequence, the
naming of states by their correspondence with behavior, and the population raster with
the state posterior over it, the behavior track beneath it and the emission matrix
beside it. The fit is supplied, so this runs without Python.

**`Energy_landscape_Kramers_template.m`**
HMM dwell times converted to attractor well depths via Kramers' escape-rate relation and
rendered as a metastable energy landscape, as a 1D double well and a 3D three-well
surface. The depths come from the data; the well positions and widths are schematic.

**`LDA_distance_and_decoding_template.m`**
Population spike counts projected onto a linear discriminant space that maximally
separates behavioral states, the distance between state clouds measured there from
robust class centroids, and cross-validated decoding of state from the same population.

**`Effective_dimensionality_bootstrap_template.m`**
Effective dimensionality of the neural manifold occupied during each behavioral state —
one manifold per state, measured as the participation ratio of the PCA eigenvalue
spectrum of the bins labeled with that state. Every session is matched to the same
number of units by repeated random subsampling so that spectra are comparable.

**`Lifetime_sparseness_tuning_template.m`**
Single-unit tuning across the three behavioral states, carrying rasters through smoothed
PSTHs and fold-change-from-baseline response AUCs to simplex coordinates and a lifetime
sparseness value per unit.

**`Intrinsic_timescale_autocorr_template.m`**
Single-unit intrinsic timescale from the autocorrelation of spontaneous spiking, with
fit-window selection past the refractory dip and rebound, single- and multi-exponential
fits, and rejection of degenerate or poorly fit units.

**`Functional_connectivity_crosscov_template.m`**
Pairwise functional connectivity from simultaneously recorded spike trains: all-pairs
cross-covariance, a 3σ significance threshold, a peak-lag inclusion gate, adjacency and
node degree, force-directed graph visualization coloured by degree, and connectivity
broken down by ensemble membership, both as within- versus between-ensemble connection
probability and as a unit-wise chord plot. 

**`Two_node_mutual_inhibition_model_template.m`**
Two-population mutual-inhibition rate model with its recurrent weights set from the
measured connection probabilities, simulated to ask whether the observed network architecture
changes is enough to deepen the attractor wells and lengthen state occupancy.

**`utils/`**
Helper functions and bundled colormaps called by the scripts above and shipped with
them. See `utils/README.md` for authorship and licensing of the third-party pieces.

---

## Demo data

`demo_data/` holds a small dataset for each script. Where a demo input is present, 
Section 1 of the script loads it automatically under a comment block headed
`DEMO DATA`: open the script and run it, with no paths to edit. To run on your 
own data instead, comment that block out and uncomment the example loader above it.

## Running the demos

Open a script and press Run, or from the command window:

```matlab
run('LDA_distance_and_decoding_template.m')
```

Each script writes its figures and a `.mat` of its outputs into a `demo_output/` folder
beside itself. The `OUTPUTS` block in each header lists what that `.mat` contains and
what each variable means.

### Run times on the demo data

Nothing here takes more than a minute to run on the demo data in a fresh MATLAB process

Two scripts deserve a note:
- `UMAP_density_map_and_clusters_template.m` needs an internet connection on its *first*
  run only, because `run_umap` downloads supporting files into `<userpath>/run_umap` the
  first time it is called. That download is not included in the run time above.
- `Effective_dimensionality_bootstrap_template.m` repeats a PCA over 250 random unit
  subsamples per state, so its run time scales with `n_bootstrap` in Section 0.

### Folders that appear when you run things

| Folder | What it is |
|---|---|
| `demo_output/` | figures and result `.mat` files written by the templates |
| `.venv/` | the Python environment, if one was created |

Neither is part of the distribution; both can be deleted and regenerated.

---

## Reproducibility and running on your own data

Templates that draw random subsamples, cross-validation folds or noise set a fixed seed
in Section 0, so repeated runs on the demo data give identical numbers. Changing or
removing that seed changes the draw; no conclusion in the manuscript rests on a
particular seed.

The `INPUTS` block at the top of each script is the specification. Section 1 is the only
section that needs changing: replace the `DEMO DATA` block with your own loader, so long
as it populates the variables that block documents.

---

## License

BSD 3-Clause License — `SPDX-License-Identifier: BSD-3-Clause`
Full text: https://opensource.org/license/bsd-3-clause

Copyright (c) 2026, Falkner Lab
All rights reserved.

This applies to the code in this folder. The bundled third-party packages keep
their own licenses: `utils/cbrewer` is BSD 2-clause and `utils/magma` is
Apache 2.0, each with its license text in its own folder.

---

MMA, Falkner Lab
