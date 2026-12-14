# ENA Code (C++ version 2.8): User Guide

*Building, running and plotting: a guide for users of the code.*
Contact: Marc Kornbleuth ([kmarc@bu.edu](mailto:kmarc@bu.edu))

## Contents

1. [What the code does](#1-what-the-code-does)
2. [What you need](#2-what-you-need)
3. [Building the code](#3-building-the-code)
4. [Settings](#4-settings)
5. [Running a steady-state map](#5-running-a-steady-state-map)
6. [Running time-dependent maps](#6-running-time-dependent-maps)
7. [The results](#7-the-results)
8. [Preparing input series from MHD solutions](#8-preparing-input-series-from-mhd-solutions)
9. [Faster input: converting to HDF5](#9-faster-input-converting-to-hdf5-optional)
10. [Making sky maps](#10-making-sky-maps)
11. [The heliopause from the magnetic field](#11-the-heliopause-from-the-magnetic-field-optional)
12. [Checking results](#12-checking-results)
13. [Common problems](#13-common-problems)
14. [Contact](#14-contact)

# 1. What the code does

The ENA code computes **all-sky maps of energetic neutral atom (ENA) flux** as seen from 1 AU, from a 3D MHD simulation of the heliosphere. For every direction on the sky (a 6° × 6° grid), it sums along the line of sight:
- the ENAs made by charge exchange between heliosheath ions and interstellar hydrogen;
- minus the ENAs lost on their way in.

It reports the result for the energy bands of IBEX-Lo, IBEX-Hi and INCA/Ultra. You choose the model in the settings file:

| Model setting (`model.populations`) | Model |
|---|---|
| `"four_population_ts"` | single-ion, four ion populations from the termination shock (Kornbleuth+2023) |
| `"extended_si"` | extended single-ion: four neutral populations, heliosheath-created pickup ions |
| `"multi_ion_inca"` | multi-ion: three ion fluids (Kornbleuth+2026) |

There are two ways to run it:
- **Steady state:** one MHD snapshot gives one set of maps.
- **Time-dependent:** a series of snapshots gives maps per time window (e.g. one map per year). This accounts for the travel time of the ENAs and the changing heliosphere along their path.

The maps are plotted with a Python script that places them in ecliptic J2000 coordinates.

# 2. What you need

## Software

| | Workstation (Linux or macOS) | NASA HECC Athena |
|---|---|---|
| C++ compiler | GCC 9 or newer (with OpenMP) | GCC through the Cray environment (`PrgEnv-gnu`) |
| Build tool | CMake 3.16 or newer | system CMake |
| HDF5 library | e.g. `sudo apt install libhdf5-dev` | module `cray-hdf5` |
| MPI (optional) | e.g. Open MPI, only for time-dependent runs on several processes | `cray-mpich` |
| Python 3 with numpy, h5py, matplotlib | for the maps and comparison tools | (optional) |
| Tecplot 360 (optional) | only to make the input files from MHD solutions (section 8); with PyTecplot, or in Tecplot's own batch mode | runs on the Aitken Rome nodes of Pleiades, not on Athena (section 8) |

## Input files

One MHD **snapshot** is four text files:

| File | Contents | Example name |
|---|---|---|
| Plasma | density, temperature and velocity of the ion fluid(s) in every grid cell | `plasma.dat` |
| Neutral | interstellar hydrogen (total, plus four populations for the extended single-ion and multi-ion models) | `neutrals.dat` |
| Boundaries | the region code of every cell (supersonic wind, heliosheath, beyond the heliopause) and the magnetic field | `boundaries.txt` |
| Streamlines | the flow streamlines, in Tecplot format | `streamlines.dat` |

- **Column layouts:** the code knows the column layout of each model's files (single-ion 12 plasma columns, multi-ion 25; the four-population neutral file has 41 columns). Only files written differently need a change in the settings.
- **Grid:** the files must cover the whole grid (by default θ = 0–174°, φ = 0–354° in 6° steps, r = 2–1472 AU in 2 AU steps). A missing or duplicated cell is an error.
- **Voyager 2 trajectory:** `enacpp/configs/v2_trajectory_sim.txt` is used to find the termination-shock distance along Voyager 2. It comes with the code.
- **Time-dependent runs** need one snapshot (four files) per time step, named with a running number, e.g. `plasma_000.dat`, `plasma_001.dat`, …
- **Making the files:** from MHD solutions, with Tecplot and the tools of section 8.
- **Sample snapshot:** the four files of a single-ion MHD solution (Kornbleuth et al. 2023; about 1 GB) are on Zenodo, [doi:10.5281/zenodo.23675226](https://doi.org/10.5281/zenodo.23675226). Section 5 shows how to download and run them.

## Directory layout

Keep this layout; the example settings files find the inputs through it:
```
ENACode/                         the repository; the top directory (you run the commands from here)
  enacpp/                        the C++ code
    configs/                     settings files
    tools/                       plotting, comparison, input-preparation and job scripts
    docs/                        this guide and the full reference
  secondary_files/input/         the input files (placeholders until you add the sample or your own)
  secondary_files/output/        the results of the master settings file
```

# 3. Building the code

You build once, after downloading a new version. The commands are run from the top directory `ENACode/`.

To get the code:
```
git clone https://github.com/SHIELD-DRIVE/ENACode.git
cd ENACode
```
Later, `git pull` in `ENACode/` fetches a new version; then build again.

## On a workstation

1. Configure:
   ```
   cmake -S enacpp -B enacpp/build
   ```
   Read the output: there must be **no** "HDF5 not found" warning.
2. Compile:
   ```
   cmake --build enacpp/build -j
   ```
3. Check the build:
   ```
   enacpp/build/test_m2 enacpp/build/test_tmp
   ```
   Expect `69 checks, 0 failures`.

The programs are now in `enacpp/build`:

| Program | Use |
|---|---|
| `ena_run` | the ENA maps (sections 5 and 6) |
| `ena_convert` | converts input snapshots to HDF5 (section 9) |
| `ena_load` | reads one snapshot and prints a summary of it |
| `ena_fixneutrals`, `ena_trace` | input preparation (section 8) |

## On Athena

Athena uses the Cray programming environment, and its login shell is csh. Type each command on its own line.

1. Switch to the GNU compilers and load HDF5:
   ```
   module swap PrgEnv-intel PrgEnv-gnu
   ```
   ```
   module load cray-hdf5
   ```
2. Configure. Use `env CXX=CC` in csh. A steady-state build doesn't need MPI:
   ```
   env CXX=CC cmake -S enacpp -B enacpp/build_nompi -DENA_WITH_MPI=OFF -DHDF5_ROOT=$HDF5_DIR -DCMAKE_CXX_FLAGS=-I$HDF5_DIR/include
   ```
   For time-dependent runs on several MPI processes, make a second build with MPI: the same line with `enacpp/build_mpi` and without `-DENA_WITH_MPI=OFF`. Check that the `cmake` output reports MPI as found.
3. Compile:
   ```
   cmake --build enacpp/build_nompi -j 8
   ```
4. Check:
   ```
   enacpp/build_nompi/test_m2 enacpp/build_nompi/test_tmp
   ```
   Expect `69 checks, 0 failures`.

The messages "No supported cpu target is set, CRAY_CPU_TARGET=x86-64 will be used" are harmless. To hide them, first run `setenv CRAY_CPU_TARGET x86-64`.

# 4. Settings

All settings are in one text file in TOML format: `name = value` lines grouped under `[section]` headers, with `#` starting a comment.

**`enacpp/configs/all_settings.toml` is the master file.** It lists every setting with its default and explanation. To make your own:
1. Copy it:
   ```
   cp enacpp/configs/all_settings.toml enacpp/configs/my_run.toml
   ```
2. Edit the copy.
3. Run the copy.

Shorter examples: `run_reference.toml` (single-ion), `run_esi.toml` (extended single-ion), `run_mi.toml` (multi-ion), `run_esi_td.toml` (time-dependent).

**Paths:**
- **Input directory (`inputs.dir`):** relative to the settings file.
- **Output directory (`run.output_dir`):** relative to the directory you run from.

## The settings most users need

| Setting | What it does | Default |
|---|---|---|
| `[model] populations` | which model (table in section 1) | `"four_population_ts"` |
| `[model] source` | `"standard"` (BU MHD model) or `"moscow"` (Moscow model, single-ion only) | `"standard"` |
| `[bands] run` | the energy bands to compute, e.g. `[3, 6, 9, 13, 14]` (table below) | `[13]` |
| `[run] output_dir` | where the results go | `"output"` |
| `[inputs] dir` | the directory of the input files | `"."` |
| `[inputs] format` | `"ascii"` (text files) or `"hdf5"` (converted files, see section 9) | `"ascii"` |
| `[[snapshot]]` | the four input file names of a steady-state run | |
| `[integration] r_lower`, `r_upper` | the radial range of the line-of-sight sum, AU | 2, 800 |
| `[physics] survival` | ENA losses on the way in | `true` |
| `[physics] extinction` | cooling of the pickup ions along the streamlines | `true` |
| `[physics] kappa`, `kappa_pui`, `kappa_ref`, `kappa_oh` | kappa values of the ion distributions (≤ 1.5 means Maxwellian) | 1 |
| `[physics] unfilled_cells` | heliosheath cells that no streamline reaches: `"error"` stops the run, `"skip"` leaves them out (section 13) | `"error"` |
| `[physics] heliosheath_gap_cells` | close gaps of at most this many cells of region 1, 2 or 5 inside the heliosheath along each line of sight, so that a speck in the region file does not cut the line of sight short (e.g. `3`; check with `ena_regions`) | `0` (off) |
| `[time_dependent] enabled` | `true` for time-dependent maps (section 6) | `false` |

The remaining settings are expert options, documented in `all_settings.toml`: the termination-shock treatment, `[region6]`, `[multi_ion]`, sensor tables and input column layouts. Leave them at their defaults unless you know you need them.

**Changing one setting for one run.** Any setting can be overridden on the command line, without editing the file:
```
enacpp/build/ena_run enacpp/configs/my_run.toml --set physics.kappa=1.6 --out kappa16
```

## Energy bands

Extended single-ion and multi-ion models. The single-ion model uses the standard IBEX-Lo energies (0.014–1.90 keV, with sub-bands); bands 9–21 are the same in all models.

| Bands | Instrument | Central energies (keV) |
|---|---|---|
| 1–7 | IBEX-Lo | 0.048 (band 1), 0.082, 0.147, 0.26, 0.51, 0.975, 1.97 (band 7); band 0 has no central energy in this table |
| 9–13 | IBEX-Hi | 0.71, 1.11, 1.74, 2.73, 4.29 (band 8 is not usable) |
| 14–17 | INCA | 8.38, 18.0, 29.0, 43.9 |
| 18–21 | Ultra / INCA, V2 energies | 33.5, 70, 80, 95 |

Bands 14–21 are evaluated at their central energy only: the map of band 21 is the ENA flux at 95 keV.

# 5. Running a steady-state map

## The sample snapshot

To try the code, download the sample input files from Zenodo ([doi:10.5281/zenodo.23675226](https://doi.org/10.5281/zenodo.23675226)) into `secondary_files/input/`, replacing the placeholder files there. From the top directory:
```
curl -L -o secondary_files/input/plasma.dat "https://zenodo.org/records/23675227/files/plasma.dat?download=1"
curl -L -o secondary_files/input/neutrals.dat "https://zenodo.org/records/23675227/files/neutrals.dat?download=1"
curl -L -o secondary_files/input/boundaries.txt "https://zenodo.org/records/23675227/files/boundaries.txt?download=1"
curl -L -o secondary_files/input/streamlines.dat "https://zenodo.org/records/23675227/files/streamlines.dat?download=1"
```
The master settings file `enacpp/configs/all_settings.toml` reads them as they are (single-ion model). Make the band 13 map and plot it:
```
enacpp/build/ena_run enacpp/configs/all_settings.toml --bands 13
python3 enacpp/tools/ena_plot.py secondary_files/output/flux_band13.h5
```
The run takes a few seconds; the plot is `secondary_files/output/flux_band13_total_nose.png`. The log warns about 427 undetermined (region 5) cells and 364 lines of sight that end in one; that is expected for this solution.

## On a workstation

From the top directory:
```
enacpp/build/ena_run enacpp/configs/my_run.toml
```

Useful options:

| Option | Effect |
|---|---|
| `--bands 3,6,9,13,14` | run these bands (overrides `[bands] run`) |
| `--out DIR` | write the results to DIR (overrides `output_dir`) |
| `--threads N` | use N processor cores (default: all) |
| `--set section.name=value` | override one setting (repeatable) |
| `--no-legacy` | do not write the legacy count-rate `.dat` files |
| `--tecplot` | also write the per-cell values of each band at its centre energy for Tecplot (single-ion model; section 7) |
| `--dump DIR` | also write intermediate arrays (HDF5), e.g. the per-cell values built from the streamlines |

The program prints its settings, checks of the inputs, and its progress. A band takes seconds to a few minutes, depending on the machine and the number of cores. The results are the same for any number of cores.

## On Athena

Runs go through the PBS batch system. `enacpp/tools/run_athena_steady.pbs` is a ready job script for one whole node (256 cores).
1. **Check the settings** at the top of the script:
   - the queue (`normal`);
   - your group (`#PBS -W group_list=…`);
   - the settings file (`CONFIG=`);
   - the bands (`BANDS=`).

   PBS does not allow a comment after a `#PBS` line on the same line.
2. **Submit** from the top directory:
   ```
   qsub enacpp/tools/run_athena_steady.pbs
   ```
3. **Check the status:**
   ```
   qstat -u $USER
   ```
   `Q` means queued, `R` running.
4. **Follow the log** while it runs:
   ```
   tail -f ena_steady_<jobnumber>.log
   ```
   Ctrl-C stops the display, not the job.

The script runs the map twice, with 256 and with 16 threads, as a check. For production runs set `CHECK_THREADS=0` to skip the second run.

# 6. Running time-dependent maps

1. **Name the snapshots with a running number.** Each MHD snapshot is four files, e.g. `time_series/plasma_000.dat`, `plasma_001.dat`, … (section 8 makes them in this form).
2. **Set the `[time_dependent]` section** in your settings file:
   ```
   [time_dependent]
   enabled = true
   start = 2005.0          # time of the first snapshot (years)
   end = 2025.0            # end of the last snapshot's time step
   dt_months = 2           # snapshot spacing
   output_start = 2009.0   # first output window
   output_end = 2025.0
   cadence = 1.0           # one map per year

   [time_dependent.files]
   first_index = 0
   plasma = "time_series/plasma_{index:03}.dat"
   neutral = "time_series/neutral_{index:03}.dat"
   boundaries = "time_series/boundaries_{index:03}.txt"
   streamlines = "time_series/streamlines_{index:03}.dat"
   ```
   (end − start)/dt snapshots must exist. Each snapshot holds unchanged for its time step; there is no interpolation between snapshots.
3. **Run** as in section 5. With an MPI build, the run can be spread over several processes, e.g. 8 processes of 16 threads each:
   ```
   mpiexec -n 8 enacpp/build_mpi/ena_run enacpp/configs/my_td_run.toml --threads 16
   ```
   `enacpp/tools/run_athena.pbs` is a job-script template for this.

**Regions with missing flux.** ENAs from far away take years to arrive. So in the first windows, some lines of sight are still missing ENAs that were made before the first snapshot. These lines of sight are:
- set to 0 by default (`include_incomplete_lines = true` keeps their partial flux);
- flagged in the output, and drawn with a box on the maps;
- listed with a WARNING in the log and in `time_dependent_summary.txt`.

Start the input series several years before the first window you want. Low energies need the longest: about 10 years at 0.15 keV.

# 7. The results

In the output directory:

| File | Contents |
|---|---|
| `flux_bandNN.h5` | the flux maps of band NN (cm⁻² s⁻¹ sr⁻¹ keV⁻¹), one per component (e.g. `transmitted`, `reflected`, `accelerated`, `solar_wind`, `total`), plus the settings and code version used |
| `flux_bandNN_<window>.h5` | the same for a time window (time-dependent runs), plus the coverage flags |
| `Opher_multiion_withneutrals<TAG>CountRateKappa<k>EbandNN.dat` | count rates in a legacy text format (tags PUI1, PUI2, PUI3, SW, CombPUIs, …), for older plotting scripts; `--no-legacy` turns them off |
| `time_dependent_summary.txt` | one line per band and window, with the coverage (time-dependent runs) |
| `heliosheath_pockets.txt` | lines of sight that cross the termination shock more than once (if any) |
| `tec/denstemptest_EbandNN.dat` | with `--tecplot` (or `[run] tecplot_cells = true`), single-ion model: every grid cell's values at the band's centre energy, for Tecplot: the population densities, temperatures and fluxes, the extinction, the partition values, the plasma, B and the neutral density, in the 43 columns of the original code's file. It has a Tecplot header, so it loads directly. About 420 MB per band. |

Maps are arrays of 30 × 60 values: θ = 0, 6, …, 174° (north pole first) by φ = 0, 6, …, 354°, in the simulation frame.

# 8. Preparing input series from MHD solutions

For time-dependent maps, every MHD solution of a series (with its neutral solution) has to become the four input files. `enacpp/tools/tecplot_prep.py` does this for the single-ion model, snapshot after snapshot. It needs Tecplot 360 (tested with Tecplot 2025 R2 and 2020 R1), run either through PyTecplot or in Tecplot's own batch mode (`--batch`, no PyTecplot needed).

**The steps of each snapshot:**

| Step | What | Done by |
|---|---|---|
| 1 | fix the neutral solution: total and per-population moments and temperatures | `ena_fixneutrals` (C++, about 30 s) |
| 1b–2d | interpolate the neutral and MHD solutions onto the spherical grid | Tecplot macros in `configs/macros/single_ion/` |
| 3 | regions; the neutral, plasma and boundaries files; the field for the streamlines | Tecplot macro |
| 4 | the streamlines | `ena_trace` (C++, a few seconds) |

About 5–6 minutes per snapshot on a 24-core workstation, most of it Tecplot's two interpolations.

**Why the streamlines are traced in C++ (`ena_trace`):**
- **Reproducible:** Tecplot's streamtraces differ between runs, even in the same session; `ena_trace` gives identical streamlines for the same field on any machine and for any number of cores.
- **Over the poles:** in the spherical grid, the cells around the north pole collapse to a line, and Tecplot's streamtraces stop there. `ena_trace` follows the flow over the pole.

**To run it:**
1. Copy the template `enacpp/configs/prep_single_ion.toml` and set your MHD solutions, neutral solutions, the spherical grid and the output folder in the copy.
2. Check the pairing of the files without Tecplot:
   ```
   python3 enacpp/tools/tecplot_prep.py enacpp/configs/my_prep.toml --dry-run
   ```
3. Run the series through Tecplot's Python environment (adjust the Tecplot path):
   ```
   /usr/local/tecplot/360ex_2025r2/bin/tec360-env -- python3 -u enacpp/tools/tecplot_prep.py enacpp/configs/my_prep.toml > prep.log 2>&1 &
   ```
   Finished snapshots are skipped, so a stopped run can be started again. The outputs are named `plasma_000.dat`, `neutral_000.dat`, `boundaries_000.txt`, `streamlines_000.dat`, …, ready for section 6.

   Without PyTecplot, use Tecplot's own batch mode instead (with `tec360` on your path):
   ```
   python3 -u enacpp/tools/tecplot_prep.py enacpp/configs/my_prep.toml --batch > prep.log 2>&1 &
   ```

**On NASA HECC.** Tecplot does not run on Athena's compute nodes, but it runs on the Aitken Rome nodes of Pleiades. `enacpp/tools/run_aitken_prep.pbs` prepares a series there, one snapshot after the other, with one Tecplot license. It copies each snapshot's inputs to the node's own disk first, because Tecplot reads its files very slowly from `/nobackup`, and keeps Tecplot on 24 cores, where it runs about twice as fast as on the whole node. It takes about 9 minutes per snapshot. On a Pleiades front end (`pfe`), from the folder holding `enacpp/`:
1. Build the two C++ programs (each line separately):
   ```
   module load gcc
   cmake -S enacpp -B enacpp/build_pfe -DENA_WITH_MPI=OFF -DENA_WITH_HDF5=OFF
   cmake --build enacpp/build_pfe -j 8 --target ena_fixneutrals ena_trace
   ```
2. In your copy of `prep_single_ion.toml`, change `enacpp/build/` to `enacpp/build_pfe/` in the two `command = [...]` lines, set your input and output folders, and check it with `--dry-run` as above.
3. In `run_aitken_prep.pbs`, set `CONFIG`, `FIRST`, `LAST` and the walltime (about 9 minutes per snapshot plus a margin), then submit it and follow its log:
   ```
   qsub enacpp/tools/run_aitken_prep.pbs
   tail -f ena_prep_<job number>.log
   ```

**Note on the maps.** The shock speed of the accelerated pickup ions is read where each streamline first becomes subsonic, inside the MHD shock. So the maps depend a little (typically 1–10% in single directions) on exactly where the streamline points fall. Keep the tracer settings at their defaults within a series, so that changes between snapshots come from the solution.

The full reference (`docs/REFERENCE.md`) describes every option of the driver and of `ena_trace`, and the tools that compare streamline files.

# 9. Faster input: converting to HDF5 (optional)

Reading the text files takes most of the time of a run. For many runs on the same snapshots, especially time-dependent runs, convert them once to binary HDF5 files:
```
enacpp/build/ena_convert enacpp/configs/my_run.toml snapshots_h5
```
The program prints the lines to put in the settings file: `format = "hdf5"`, and the new file names. The maps are identical to those from the text files.

# 10. Making sky maps

`enacpp/tools/ena_plot.py` draws the maps in ecliptic J2000 coordinates, in a Mollweide projection (Python 3 with numpy, h5py and matplotlib):
```
python3 enacpp/tools/ena_plot.py OUT/flux_band13.h5
python3 enacpp/tools/ena_plot.py OUT/flux_band13.h5 --view tail
python3 enacpp/tools/ena_plot.py OUT/flux_band*.h5 --config enacpp/configs/plot_settings.toml --out maps
```

| Option | Effect |
|---|---|
| `--view nose` / `tail` / `ecliptic` | centre on upwind (default), downwind, or ecliptic (0°, 0°) |
| `--scale S` | multiply the flux by S; the title shows "(Flux x S)" |
| `--normalize` | divide each map by its own maximum; colour range 0–1 (see below) |
| `--vmin A --vmax B` | colour-bar range (default: per-band limits, else the map's own range) |
| `--legend-style integer` / `float` / `exponent` | colour-bar number format |
| `--component accelerated` | plot one component (default `total`) |
| `--log` | logarithmic colour scale |
| `--format pdf` | PDF (or png, eps, svg) |
| `--ratio OTHER.h5` | the ratio of two runs' maps |
| `--idl --projection hammer` | the placement and projection of the original IDL plots, for comparison with old figures |
| `--movie` | time-dependent maps: one movie per band, the windows in time order (see below) |

- **Settings file:** `enacpp/configs/plot_settings.toml` holds all plot settings.
- **Legacy files:** the plotter also reads the legacy count-rate files (`…CountRate…EbandNN.dat`).
- **On Athena:** the system `python3` has no numpy, h5py or matplotlib. Make a Python environment once (section 13, "externally-managed-environment"), then in each new session first:
  ```
  module load cray-python
  source ~/ena-env/bin/activate.csh
  ```

**Movies of time-dependent maps.** `--movie` turns the maps of a time-dependent run into one movie per band, the time windows in order, each frame labelled with its window in large type:
```
python3 enacpp/tools/ena_plot.py OUT/flux_band*_*.h5 --movie --out maps
python3 enacpp/tools/ena_plot.py OUT/flux_band13_*.h5 --movie --frame-seconds 0.5
python3 enacpp/tools/ena_plot.py OUT/flux_band13_*.h5 --movie --normalize
```
- **Frame time:** `--frame-seconds` (default 1 second per window).
- **Colour range:** the same in every frame of a band (the band limits or `--vmin`/`--vmax`, otherwise one range over all the band's windows), so changes in brightness are real.
- **Normalized movies:** with `--normalize`, each frame is divided by its own maximum and drawn from 0 to 1. The overall rise and fall of the flux drops out, so the movie shows only how the pattern of the map changes. The maximum of each frame is printed under the map.
- **Colour bar:** continuous and the same in every frame. A GIF holds at most 256 colours, so every frame uses one fixed palette taken from the colour map.
- **Format:** GIF by default, which plays in browsers and slide software and needs nothing beyond matplotlib; `--movie-format mp4` makes an MP4 where the `ffmpeg` program is installed.
- **Output:** `flux_bandNN_total_nose_movie.gif` (with the component and view in the name) in `--out` or next to the files. All other options (view, component, scale, …) apply as for single maps.
- **Progress:** every frame is drawn twice (to give all frames the same size), so a band can take a minute or more on a front end; the log prints `band NN: …` and `frame k of n`.

# 11. The heliopause from the magnetic field (optional)

The region codes of the boundaries files come from the input preparation, where the heliopause is set by `Hplim` and the flow speed. In the low-latitude heliotail that test cannot separate the solar field (inside the heliopause) from the region where field lines have reconnected with the interstellar field. The field lines themselves can: a line that never reaches the interstellar medium is solar field. `ena_fieldtopo_mhd` follows the field line through every heliosheath cell (region 3 or 6) of each snapshot, in the original MHD solution, and writes a copy of the boundaries file in which every such cell whose line reaches the interstellar medium is region 2. Nothing else changes: the termination shock, the other regions, and the plasma, neutral and streamline files stay as they are.

**What counts as the interstellar medium:** \|z\| ≥ 500 AU (z along the solar rotation axis), or leaving the MHD domain on the nose side. A line that reaches neither within 10,000 AU of path counts as solar field. The Developer Manual (section 9.10) gives the exact definition and the checks behind it.

**What you need:** the run's settings file reading the text inputs (`inputs.format = "ascii"`), the MHD solutions (`.plt`) of the series, and `ena_fieldtopo_mhd` built (`cmake --build enacpp/build_nompi --target ena_fieldtopo_mhd`).

**1. A list of the MHD files,** one per line in snapshot order (line 1 = snapshot 0), with the same files the input preparation used. In the `mhd` folder, for example:
```
ls mhd/3d__var_1_t*.plt | sed 's|^mhd/||' > mhd/mhd_list.txt
```
Paths in the list are taken relative to the list's folder. Keep exactly as many lines as the run has snapshots (remove a solution after the last time cell).

**2. One snapshot first,** on a compute node (reading an MHD solution takes 20–30 GB of memory):
```
qsub -I -q normal -l select=1:ncpus=256:model=tur_ath -l walltime=01:00:00 -W group_list=s8440
```
then, in the top folder:
```
enacpp/build_nompi/ena_fieldtopo_mhd --ena-config enacpp/configs/my_td_run.toml --mhd-list mhd/mhd_list.txt --snapshots 40 --rewrite-boundaries --edge-ism nose --out topo_040.dat --threads 256
```
This writes `time_series/boundaries_040_topomhd.txt` and `topo_040.dat`, about 3 minutes in all. In Tecplot, load `topo_040.dat` and contour `region (topology)` (the regions the run will use) or `topology` (1 closed, 3 interstellar, 4 connected to the interstellar medium).

**3. All snapshots:** set `CONFIG`, `MHDLIST` and `SNAPSHOTS` in `enacpp/tools/run_athena_fieldtopo_mhd.pbs`, then
```
qsub enacpp/tools/run_athena_fieldtopo_mhd.pbs
```
About 3 minutes per snapshot (120 snapshots: about 6 hours, within the normal queue's 8 hours). Snapshots already done are skipped, so a stopped job is simply submitted again. A snapshot that cannot be read is reported as `FAILED` at the end of the log, and the others go on.

**4. Use the new files:** under `[time_dependent.files]` of the run's settings file,
```
boundaries = "time_series/boundaries_{index:03}_topomhd.txt"
```
then run `ena_run` as before. The original boundaries files are kept: going back is the old line.

**Checks:**
```
grep -E "WARNING|FAILED" ena_topo_mhd_*.log
ls secondary_files/input/time_series/boundaries_*_topomhd.txt | wc -l
```
The second command should print the number of snapshots.

| Option | Effect |
|---|---|
| `--subcell 3` | 3 × 3 field lines per cell instead of the centre; the cell becomes region 2 if most of them reach the interstellar medium. Changes few cells; takes more than twice as long |
| `--edge-ism nose` | leaving the MHD domain counts as the interstellar medium only on the nose side (a line can leave down the tail while still in the heliotail) |
| `--allow-truncated` | use an MHD file that lacks only the end of its brick list (an incomplete copy); without it such a file is an error |
| `--overwrite` | write copies that exist already again (e.g. after changing an option) |
| `--suffix _name` | another ending for the copies than `_topomhd` |

**A quicker, coarser version:** `enacpp/build_nompi/ena_fieldtopo enacpp/configs/my_td_run.toml --snapshots all --rewrite-boundaries --ism-regions none --edge-ism nose` does the same from the magnetic field in the boundaries files themselves, in seconds per snapshot, and writes `boundaries_NNN_topo.txt`. The ENA grid is coarse (6° cells), and at low latitudes in the tail field lines leak out of the heliosphere on it: for 2010-02-06 it opened the tail about 100 AU too early and changed about three times as many cells inside 800 AU. Use it for a quick look, and `ena_fieldtopo_mhd` for results.

# 12. Checking results

| Tool | Use |
|---|---|
| `python3 enacpp/tools/same_maps.py DIR1 DIR2` | are two runs bit-identical (same machine)? |
| `python3 enacpp/tools/compare_runs.py REF OTHER --rtol 0.01` | do two runs agree (e.g. workstation and Athena, or two input versions)? Reports each map as identical, agreeing within the tolerance, or different, with the worst cells. Give folders, not wildcards. |
| `python3 enacpp/tools/compare_inputs.py A B [A2 B2 …]` | do two sets of input files agree? Files in pairs; streamline files are compared streamline by streamline. |

# 13. Common problems

| Problem | Solution |
|---|---|
| `cmake` reports "HDF5 not found", or compiling stops at `hdf5.h` | Load HDF5 first (`module load cray-hdf5` on Athena; `libhdf5-dev` on Ubuntu), delete the build directory, and configure again. On Athena add `-DHDF5_ROOT=$HDF5_DIR -DCMAKE_CXX_FLAGS=-I$HDF5_DIR/include`. |
| `CXX=CC: Command not found` | Your shell is csh: write `env CXX=CC cmake …`. |
| `qsub: directive error` | A `#PBS` line has a comment after it; remove the comment. |
| "cannot open" an input file | `inputs.dir` is relative to the settings file, not to where you run from. |
| A run on many cores is no faster than on a few | The threads are all on one core: in a job script, set `OMP_PROC_BIND=spread` and `OMP_PLACES=cores` (as `run_athena_steady.pbs` does), and do not start a steady-state run with `mpiexec`. |
| The run stops: "region 3/6 cells left empty" | Part of the heliosheath has no streamline data. The log lists the cells. `[physics] unfilled_cells = "skip"` leaves them out of the maps and lets the run continue. |
| Building stops with "no matching function for call to 'from_chars'" | An older version of the code with GCC 9 or 10 (e.g. on a Pleiades front end): use the current version, which builds with GCC 9 and newer. |
| "PyTecplot is not available" | Run the preparation with `--batch` (Tecplot's own batch mode), or install PyTecplot. |
| The input preparation is very slow on a NASA node | Use `run_aitken_prep.pbs`: it copies the inputs to the node's disk and keeps Tecplot on 24 cores. |
| "error: externally-managed-environment" from `pip` | Install the Python packages in a virtual environment: `python3 -m venv ~/ena-env`, then `~/ena-env/bin/python3 -m pip install numpy h5py matplotlib`. |
| WARNING about regions with missing flux | Time-dependent run: the first windows are too close to the first snapshot for that energy (section 6). |
| `python3: No match.` (csh) | A wildcard in the command matched no file, e.g. a mistyped folder name; it does not mean that Python is missing. |
| "Permission denied" when a map or movie is written | The output folder, or a file of that name in it, is not writable: write to another folder with `--out`. |
| `ena_fieldtopo_mhd`: "… N files for M snapshots" | The MHD list has a line too many or too few (section 11). |
| `ena_fieldtopo_mhd`: "unexpected end of file" or "read error" | Check the MHD file: `python3 enacpp/tools/plt_header.py FILE.plt` ends with "match" or "MISMATCH". A matching file had a read error of the file system: run that snapshot again. A short file needs `--allow-truncated` (if only its last bricks are missing) or replacing. |
| WARNING about region-5 cells or heliosheath pockets | The region codes in `boundaries.txt` have undetermined cells or a wavy termination shock; the log and `heliosheath_pockets.txt` give their locations. |

**More detail:**
- `enacpp/docs/REFERENCE.md`: the full reference (every program, option and check).
- `enacpp/CHANGES_FROM_IDL.md`: the code began as a port of an IDL code; this lists every difference from it.

# 14. Contact

For questions about the code, its inputs or its results, contact **Marc Kornbleuth**, [kmarc@bu.edu](mailto:kmarc@bu.edu).
