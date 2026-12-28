# FUSE figures

## Differentiable FUSE v2 schematic

[fuse_v2_schematic.R](fuse_v2_schematic.R) draws the water balances, snow
elevation bands, two soil stores and unit hydrograph routing. The geometry
is schematic. No model run or input data are needed.

### Reproduce the figure

Use R with Cairo graphics support. The script uses the standard R packages
`grid` and `grDevices`. Install DejaVu Sans to match the headings in the
reference figure. R may substitute fonts if they are unavailable.

From the repository root, run

```sh
Rscript --vanilla docs/figures/fuse_v2_schematic.R
```

From another working directory, pass the full path to the script.
For example, if the repository is in `~/models/fuse`, run

```sh
Rscript --vanilla "$HOME/models/fuse/docs/figures/fuse_v2_schematic.R"
```

### Outputs

The script creates `docs/figures/generated/` beside the script and replaces
these files on each run. Git ignores the generated directory.

| File | Format |
| --- | --- |
| `fuse_v2_schematic.pdf` | Vector figure for the manuscript |
| `fuse_v2_schematic.svg` | Vector figure for editing |
| `fuse_v2_schematic.png` | 600 dpi raster figure |

The figure is 180 mm wide. Edit the drawing in the R script and regenerate
all three formats together.
