# Scripts

## Requirements

- **jpp** — the KM3NeT software framework must be installed.
- **`JPP_DIR`** — environment variable pointing to the jpp installation root. The scripts source `$JPP_DIR/setenv.sh` at startup.
- **`ROOTSYS`** — environment variable pointing to a ROOT installation (loaded transitively via `setenv.sh`).
- **ImageMagick** (`montage`) — used to tile per-PMT plots into per-module summary images.

Set the variables before running any script, e.g.:

```sh
export JPP_DIR=/path/to/jpp
export ROOTSYS=/path/to/root
source $JPP_DIR/setenv.sh $JPP_DIR
```

---

## JPlotAcceptance.sh

Plots the gain (ToT), hit rate, and time-series rate for every PMT on every DOM in a detector, then tiles them into per-module montage images.

### Usage

```sh
./JPlotAcceptance.sh <JFit_TOT file> <JDA file> <detector file> <output directory>
```

| Argument | Description |
|---|---|
| `<JFit_TOT file>` | ROOT file produced by `JFitToT` containing per-PMT ToT histograms |
| `<JDA file>` | ROOT file produced by `JDA` containing per-PMT rate and time distributions |
| `<detector file>` | Detector description file (`.detx`) passed to `JPrintDetector` and `getModule` |
| `<output directory>` | Directory where output images are written (must exist) |

### Output

For each module the script produces three montage images (6×6 grid of per-PMT plots):

| File | Content |
|---|---|
| `<MODULE>_gain.<FORMAT>` | ToT distributions (gain proxy) for all 31 PMTs |
| `<MODULE>_rate.<FORMAT>` | Hit-rate distributions [kHz] |
| `<MODULE>_time.<FORMAT>` | Rate vs. frame-index time series |

The default output format is `gif`. Override it with the `GRAPHICS_FORMAT` environment variable:

```sh
GRAPHICS_FORMAT=png ./JPlotAcceptance.sh ...
```

Set `GRAPHICS_BATCH=""` to open plots interactively instead of writing to disk.

### Example

```sh
mkdir -p plots
./JPlotAcceptance.sh output_jfittot.root output_jda.root detector.detx plots/
```
