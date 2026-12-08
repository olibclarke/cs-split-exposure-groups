# Particle exposure-group splitting

`split_particle_exposure_groups.py` creates one External particle result with
updated `ctf/exp_group_id` values. It replaces existing groups globally by default.
Use `--subdivide-existing` to split each input group independently.
Replacing multiple input groups emits a warning in the terminal and External
job log.
Particle UIDs, images, alignments, and the other CTF parameters are preserved.
IDs start at zero.

`exposure-index` is the primary mode. The alpha, micrograph alpha, relative ice
thickness, and detector position modes are **experimental**. Use `--dry-run`
to inspect the counts and ranges before selecting groups for refinement.

Install NumPy and a CryoSPARC Tools version that matches your server's minor
version. For a CryoSPARC 5.0 server, for example:

```bash
python3 -m pip install numpy 'cryosparc-tools>=5.0,<5.1'
```

The script uses `~/instance_info.json` by default, or a path supplied with
`--instance-info`. Keep the connection JSON private. The script only needs
API access to CryoSPARC.

## Guided setup

```bash
python3 split_particle_exposure_groups.py
# Or start with the project and workspace:
python3 split_particle_exposure_groups.py P3 W2
```

The chooser lists projects, workspaces, and compatible result groups. Enter source
job UIDs directly. Use `--interactive` to complete a partially specified command.

## Explicit CLI

Contiguous blocks in exposure-index order:

```bash
python3 split_particle_exposure_groups.py P3 W2 \
  --particles-job J42 --particles-group particles \
  --mode exposure-index -n 8 --dry-run
```

Split each image-shift group into four blocks in exposure-index order:

```bash
python3 split_particle_exposure_groups.py P3 W2 \
  --particles-job J42 --mode exposure-index \
  --subdivide-existing -n 4 --dry-run
```

In guided setup, choose `subdivide` at the existing exposure groups prompt.
Each parent group gets its own bins in the selected exposure order. The bins
balance micrograph counts within each parent, so corresponding bins can span
different exposure-index ranges in different parents. For example, eight image
shift groups yield 32 subgroups if each has enough matching micrographs.

The dry run and job log list the original group ID, the first new subgroup ID,
and counts in subgroup order. For exposure-index mode they also list the first
and last index in each ordered subgroup. If the selected mode cannot make the
requested number of nonempty bins, the error identifies the parent group. When
using `--unmatched-micrographs separate`, each affected parent gets its own
extra subgroup. Detector subdivision uses the same grid for every parent.
Micrograph alpha subdivision computes medians within each parent.

Use a specific exposure result and retain any unmatched particles in an extra
group:

```bash
python3 split_particle_exposure_groups.py P3 W2 \
  --particles-job J42 --mode exposure-index -n 50 \
  --micrographs-job J20 --micrographs-group exposures \
  --unmatched-micrographs separate --dry-run
```

Add `--dry-run` to load the metadata and print the assignment summary without
creating a job. `--output-name` defaults to `particles`; `--title` sets the External
job title. Group names are auto-selected only when unambiguous.

## Experimental CLI examples

```bash
# Eight bins of the input refinement scale
python3 split_particle_exposure_groups.py P3 W2 \
  --particles-job J42 --mode alpha -n 8 --dry-run

# Three bins of median particle alpha per micrograph
python3 split_particle_exposure_groups.py P3 W2 \
  --particles-job J42 --mode micrograph-alpha -n 3 --dry-run

# Three bins of the Relative Ice Thickness score from Patch CTF Estimation
python3 split_particle_exposure_groups.py P3 W2 \
  --particles-job J42 --mode ice-thickness -n 3 \
  --micrographs-job J20 --micrographs-group exposures --dry-run

# Approximately ten detector regions
python3 split_particle_exposure_groups.py P3 W2 \
  --particles-job J42 --mode detector-position -n 10 --dry-run
```

## Assignment rules

- **Alpha (experimental):** sort `alignments3D/alpha` ascending, breaking ties by particle UID.
  Each group contains either floor(N/n) or ceil(N/n) particles. Equal alpha values
  can straddle boundaries to keep counts balanced. At least n particles are required.
- **Micrograph alpha (experimental):** rank micrographs by the median `alignments3D/alpha` of
  their input particles. The script uses the raw median, including for micrographs
  with few particles. Use alpha values from a common refinement.
- **Ice thickness (experimental):** rank micrographs by `ctf_stats/ice_thickness_rel` from the
  selected micrograph result. This is CryoSPARC's relative spectral score.
  Match exposures to particles by micrograph UID. Every represented exposure
  needs a valid score. Use `--ice-thickness-field PREFIX/FIELD` for a different
  numeric thickness measurement. Use comparable CTF processing across the inputs.
- **Exposure index:** by default use the supplied micrograph dataset's row order.
  Match particle `location/micrograph_uid` to micrograph `uid`, retain only
  micrographs represented by the particles, and split their ordered list into
  n contiguous blocks with counts differing by at most one. All particles from
  one micrograph stay together; particle counts can differ substantially.
  At least n matched micrographs are required. By default, unmatched micrographs
  cause an error. In guided mode you can choose to put their particles into one
  extra group, or set `--unmatched-micrographs separate` in the CLI. With
  `-n 50`, groups 0–49 are ordered blocks and group 50 holds the unmatched
  particles. The summary reports how many micrographs and particles are in that
  group. Duplicate UIDs in the exposure input still cause an error.
- **Detector position (experimental):** divide normalized X/Y coordinates into a rectangular
  equal-area grid. Floor/ceiling candidates around the ideal dimensions
  sqrt(n × aspect) and sqrt(n / aspect) are compared by distance from n,
  then cell squareness. For a square detector, n=6 gives 3×2 and n=10 gives 3×3.
  Aspect ratio means width/height; it is inferred from
  `location/micrograph_shape` (height, width), or defaults to 1 with a message.
  Override with `--detector-aspect`. Mixed aspect ratios require an override.
  IDs increase across X, then Y. Internal boundaries belong to the higher cell;
  coordinates exactly equal to 1 belong to the final cell. Empty cells keep their
  IDs, so occupied exposure groups can be fewer than grid cells. Large sparse
  grids report counts by ID for occupied cells.

The summary reports the requested and actual group counts, occupied groups, and
particle counts for every group. Non-finite values, invalid coordinates, empty
particle sets, and duplicate particle UIDs are rejected before job creation.
The micrograph alpha and ice thickness modes target equal particle counts while
keeping each micrograph intact. They report each group's micrograph count and
statistic range. Exact ties are ordered by micrograph UID and can straddle a
boundary. The alpha, micrograph alpha, and thickness modes reject constant
scores when more than one group is requested.

## Exposure-index provenance

CryoSPARC's [explanation of the Curate Exposures index](https://discuss.cryosparc.com/t/4688)
describes input exposure order inherited from import, originally alphabetically
ordered input filenames. The index is not reliably an acquisition timestamp and
may differ across job outputs. Supply the micrograph group whose ordering you
intend to use; this script does not sort filenames or random UIDs to reconstruct it.

Particle metadata usually carries `location/micrograph_uid` and
`location/micrograph_path`. The UID identifies the source exposure. Its index
comes from its row in the selected exposure dataset.

Without an explicit exposure source, the script follows connected particle and
exposure inputs to find the nearest exposure result that covers every represented
micrograph UID. If it cannot find a complete match, or equally close results give
different orders, guided mode asks for a source. Automatic lookup follows
connected location and image slots. If a relevant slot is pinned to an
intermediate version, choose the order explicitly with `--micrographs-job` and
`--micrographs-group`, or use a saved exposure index field.

For datasets carrying a saved numeric index, use `--exposure-index-field PREFIX/FIELD`.
With `--micrographs-job`, the field is read from micrographs; without it, the
field must be present on the particles and consistent within each micrograph.
Ties between micrograph indices are resolved by micrograph UID.

The External job connects the particle input and any supplied micrograph input,
uploads the complete CTF slot with updated group IDs, and passes through the
other particle slots. After finalization, the script reloads the result and
verifies the assigned IDs and every preserved field by particle UID.

## Local checks

```bash
python3 -B -m unittest -v test_split_particle_exposure_groups.py
```

These tests exercise metadata assignment and mock the API workflow. A live
CryoSPARC run is still needed to validate your installation's server behavior.
