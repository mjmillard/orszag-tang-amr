# Reference data: PLUTO Orszag–Tang snapshot

The PLUTO comparison uses the $t = 3.1$ snapshot ($256^2$ cells) from the example data of [PyPLUTO's Orszag–Tang test](https://pypluto.readthedocs.io/en/stable/test02_ot.html).

| | |
| --- | --- |
| Repository | [GiMattia/PyPLUTO](https://github.com/GiMattia/PyPLUTO), tag `v1.2.6`, commit `36bfdc5261154a8d7a468ec3480ff2e01bb4a820` |
| Files | `Examples/Test_Problems/MHD/Orszag_Tang/`: `data.0001.dbl`, `dbl.out`, `grid.out` |
| Produced by | PLUTO 4.4-patch3 (from the `grid.out` header), configuration 2 according to the PyPLUTO docs |
| Code reference | A. Mignone et al., *PLUTO: A numerical code for computational astrophysics*, Astrophys. J. Suppl. 170 (2007) 228–242; <https://plutocode.ph.unito.it> |

`make_figures.jl reference` downloads the files into `data/raw/pluto_ot/` (gitignored) and checks them against the sizes and SHA-256 hashes in [`reference_manifest.toml`](reference_manifest.toml). Only `make_figures.jl manifest` rewrites the manifest.

The dataset has no `pluto.ini` or `definitions.h`. [`analysis/pluto.jl`](../analysis/pluto.jl) infers the normalization from the conserved mean density and total energy and checks it on every load. It matches the initial condition in [`simulation/orszag_tang.jl`](../simulation/orszag_tang.jl), with magnetic pressure $\lvert\mathbf{B}\rvert^2/2$.
