# UPO pocket analysis workflow



A collection of Python and shell scripts for analysing heme-containing unspecific
peroxygenase (UPO) structures. The workflow trims low-confidence C-terminal
regions, identifies fpocket pockets near the heme, prepares Rosetta relaxation
constraints, estimates local pocket volume and surface composition, combines
results with UPO metadata, and creates figures.

The repository is organized for review and reuse. Machine-specific paths were
replaced with repository-relative paths, intermediate filenames were aligned
across the included stages, generated result tables and logs were removed, and
external input structures are not bundled. The analysis algorithms and their
scientific parameters remain defined in the scripts.



#### Workflow overview



|Stage|Purpose|Main scripts|
|-|-|-|
|1. Structure preparation|Trim low-confidence C-terminal residues and run fpocket on input and trimmed structures; summarize pockets by heme proximity.|`1\_trimm\_cterm\_heme\_all.py`, `1\_fpocket.sh`, `1\_extract\_closest\_heme\_pocket.py`|
|2. Relaxed-structure branch|Map selected residues from the alignment, create heme constraints, run Rosetta Relax, then run fpocket and summarize the relaxed structures. This is a separate branch from the initial-structure pocket-volume analysis below.|`2\_list\_MSA\_Cys\_Glu.py`, `2\_create\_rosetta\_relax\_csts.py`, `2\_run\_rosetta\_relax\_batch.sh`, `2\_fpocket.sh`, `2\_extract\_closest\_heme\_pocket.py`|
|3. Local pocket properties|Restrict pocket spheres by distance to heme iron, estimate local volume, generate PyMOL scenes, and calculate local surface composition.|`3\_postprocess\_fpocket\_local\_volume\_sidechains\_batch.py`, `3\_local\_atom\_based\_hydrophobicity\_batch\_all\_surface\_unique\_noweighting.py`, `3\_run\_all\_pml.sh`|
|4. Integration and figures|Merge local properties with metadata, select the largest pocket per UPO, and generate comparison plots.|`4\_merge\_csv\_files.py`, `4\_filter\_highest\_volume\_pocket.py`, `4\_graphs\_\*.py`, `4\_barchart\_\*.py`, `4\_radar\_plot\_pocket\*.py`|

#### 

#### Methods at a glance



The local-pocket volume calculation retains fpocket spheres within 13.5 Å of
the heme iron and estimates their union volume on a 0.5 Å voxel grid. The
surface-composition script counts unique neighboring atoms within 2.0 Å of the
retained sphere surfaces; the script name indicates the no-weighting analysis.
These values are configurable in the corresponding scripts and should be
reported with any reuse of the workflow.



#### Requirements



* Linux or WSL for the shell scripts.
* Python 3 and the packages in [`requirements.txt`](requirements.txt).
* [fpocket](https://github.com/Discngine/fpocket) for pocket detection.
* Rosetta Relax for structure relaxation. Rosetta is distributed under its own licensing terms; install it separately.
* PyMOL for rendering the generated `.pml` scenes.

Install the Python packages in a virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

The scripts write generated structures, CSVs, logs, PyMOL scripts, and figures
under the project directory. Keep large or restricted source structures local
under `input\_pdbs/`.



#### Inputs



1. Put the input PDB structures in `input\_pdbs/`. Include the reference structure
`AboUPO.pdb`, which is used by the local-pocket visualization stage.
2. Put the aligned FASTA file `MSA\_all\_UPOs.fa` in `input\_pdbs/` for the Rosetta
constraint stage.
3. The UPO subclade lookup table is included at
`data/reference/4\_UPOs\_subclade\_clusters.csv`. Although the filename ends in
`.csv`, this file is tab-delimited and the merge script reads it accordingly.

The repository does not include original structures, alignments, Rosetta output,
fpocket output, or result tables. These inputs are required to reproduce a full
analysis.



#### Running the workflow



There are two ways to use the workflow:

* Run the full sequence with one command: `bash scripts/run\_pipeline.sh all`.
* Run a selected stage, or call the individual scripts yourself.

The driver stops if a required command or input is missing. It runs stages in
order and requires fpocket, Rosetta Relax, PyMOL, the Python packages, and the
input files described above for a full run. Each stage can also be run on its
own after its required previous-stage outputs exist:

```bash
bash scripts/run\_pipeline.sh 1       # initial structures and fpocket
bash scripts/run\_pipeline.sh 2       # Rosetta-relaxed branch
bash scripts/run\_pipeline.sh 3       # local pocket properties
bash scripts/run\_pipeline.sh render  # optional PyMOL scene rendering
bash scripts/run\_pipeline.sh 4       # merged tables and plots
```

Run commands from the repository root. The equivalent individual commands for
structure preparation are:

```bash
python scripts/1\_trimm\_cterm\_heme\_all.py
bash scripts/1\_fpocket.sh
python scripts/1\_extract\_closest\_heme\_pocket.py
```

Prepare and relax structures (set the Rosetta executable path for your system):

```bash
python scripts/2\_list\_MSA\_Cys\_Glu.py
python scripts/2\_create\_rosetta\_relax\_csts.py
ROSETTA\_RELAX\_BIN=/path/to/relax.static.linuxgccrelease \\
  bash scripts/2\_run\_rosetta\_relax\_batch.sh
bash scripts/2\_fpocket.sh
python scripts/2\_extract\_closest\_heme\_pocket.py
```

Run local-pocket analysis for the initial structures (the current settings point to the `1\_fpocket` results):

```bash
python scripts/3\_postprocess\_fpocket\_local\_volume\_sidechains\_batch.py
python scripts/3\_local\_atom\_based\_hydrophobicity\_batch\_all\_surface\_unique\_noweighting.py
```

The local-pocket script also writes Windows/WSL PyMOL scenes. If your WSL
distribution is not named `Ubuntu`, set `UPO\_POCKETS\_WSL\_ROOT` to the UNC prefix
for your distribution (for example `//wsl.localhost/<DistroName>`). To render the
Linux scenes, run:

```bash
bash scripts/3\_run\_all\_pml.sh
```

After the local-volume and surface-composition CSVs have been generated, merge
them with the included UPO metadata and create the largest-pocket table:

```bash
python scripts/4\_merge\_csv\_files.py
python scripts/4\_filter\_highest\_volume\_pocket.py
```

The plotting scripts in `scripts/` can then be run individually. Plotly HTML
output is self-contained; PNG/SVG export requires Kaleido and a compatible
headless rendering setup.



#### Configuration



All Python analysis scripts resolve files relative to the repository root by
default. Set `UPO\_POCKETS\_ROOT` if the analysis files are stored elsewhere. The
Rosetta batch script accepts `ROSETTA\_RELAX\_BIN`; the default points to a common
user-local Rosetta installation. The WSL scene generator accepts
`UPO\_POCKETS\_WSL\_ROOT`.

Several scientific settings (for example chain identifiers, confidence cutoffs,
heme-distance cutoffs, and plotting selections) are currently constants near
the top of the relevant scripts. Review these settings before applying the
workflow to a different dataset.



#### Scope and reproducibility



This repository contains research scripts, not a fully self-contained analysis
package. Reproduction requires the relevant structures and alignment, external
binaries, and compatible versions of those programs. Generated files are
ignored by Git to keep the repository focused on source code and reference
metadata. No analysis output or performance claim is implied by the scripts
alone.



https://doi.org/10.1021/acscatal.6c06279

