# AndersonBHZ

The free tight-binding and local Chern marker drivers support BHZ
and Kane–Mele. Mean field, DMFT, Born and spectrum workflows remain
BHZ-specific.

## Free seeds and local markers

Build with the ScaLAPACK-enabled installation of
[SciFortran](https://github.com/SciFortran/SciFortran)
(local checkout at `$HOME/projects_src/scifor`) and DMFTtools visible
to pkg-config. The default executable directory is `$HOME/.bin`.

```sh
make tb lcm tb_km lcm_km
km_2d INPUTFILE=examples/KM.conf
lcm_km_2d INPUTFILE=haldane/seed_42/used.KM.conf LCM_MAP=T
km_2d INPUTFILE=examples/KM_Rashba.conf
lcm_km_2d INPUTFILE=rashba/seed_42/used.KM_Rashba.conf LCM_MAP=T
```

Run both steps from the same directory when PREFIX is relative.
Use a distinct PREFIX for each model, size and disorder strength.
The seed builder reuses erandom_IDUM.restart first, then
erandom_IDUM.used, and generates a new field only if neither exists.
KM stores two independent scalar potentials per cell in A,B order.
Both spins see the same realization. BHZ stores one value per cell.

| BHZ | Kane–Mele | Task |
| --- | --- | --- |
| Abhz_2d | km_2d | Save input, disorder and polarizations |
| lcm_Abhz_2d | lcm_km_2d | Rebuild one seed and compute markers |

The executable supplies the default MODEL. An explicit MODEL must
match it. BHZ_PBC controls both lattices. SPIN_BLOCKS selects

- `1` for one up block and its time-reversed partner
- `2` for independent up and down solves
- `0` for the full matrix with four states per cell

The KM basis is (A up, B up, A down, B down). Local Tz measures
half the A minus B density. The nearest-neighbor amplitude is
-KM_T, the staggered potential is ±KM_MASS and the directed A-A
hopping along a1 is KM_T2 exp(-i sigma KM_PHASE). KM_RASHBA defaults
to zero. A nonzero value requires SPIN_BLOCKS=0 and disables the
spin-conserving localizer. The full LCM uses projected spin sectors.
Occupation follows MU, with no adjustment to force half filling.

The examples use a Haldane sector and the spin-mixing KM couplings
from [FBM25 and its supplement](https://arxiv.org/pdf/2503.23188v2).
Sizes and disorder strengths are small test choices. The sign of
the spin Chern number depends on the phase and orientation.
The continuous half difference is saved in z2.dat and
spin_chern_combination.dat. No spatial averaging, modulo operation
or folding into [0,1] is applied. Maps trace over each cell, using
the fractional B offset (1/3,1/3) in the position operators.

For an independent NumPy comparison of the periodic maps, run
`python3 tests/check_km.py "$HOME/.bin" --mpi`. Omit `--mpi` to
check only LAPACK. The MPI check uses two OpenMPI ranks.

## Source layout

- COMMON reads inputs and sets dimensions and orbital positions.
- TB_BUILD defines hoppings, disorder and shared CSR assembly.
- TB_SOLVE solves a supplied matrix and manages eigensystems.
- TB_LCM computes Bloch and real-space invariants and maps.
- TB_LOCALIZER implements the periodic spectral localizer.
- TB_DRIVERS contains run_tb and run_lcm. Programs in drivers/
  select the model and default input.

## Radial correlations of the local marker

For KM select the triangular Bravais metric explicitly. Distances
are in primitive-vector units. These are cell correlations.

```sh
python3 python/lcm_radial_correlation.py --lattice km -o km_radial.dat \
  haldane/seed_*/PBC_Local_SpinChern_Marker.dat
```

Given the periodic marker maps already written by `lcm_Abhz_2d`, run
one analysis per physical point (same `M`, `W`, size, disorder model,
and marker channel), passing one map per independent seed:

```sh
python3 python/lcm_radial_correlation.py -o lcm_radial.dat \
  run/W6.5/seed_*/PBC_Local_SpinChern_Marker.dat
```

The script requires NumPy and accepts the driver's three-column
`x y marker` files, including either spin-resolved map. It uses the
continuous marker as supplied and the minimum-image distance on the
periodic BHZ grid. The default range is `0 <= R <= min(Nx, Ny)/2`.
Use `--max-radius` to change it. Radii are in lattice spacings. Only
exact shells present on the grid are written. The third column is the
number of distinct displacements per origin on each shell.

The estimator uses the seedwise variance normalization in Eqs. (4)–(5) of
[Favata, Baù and Marrazzo](https://arxiv.org/html/2503.23188v2)
and averages all ordered pairs on each shell, then all seeds.
By default (`--centering sample`), each seed's spatial mean is
subtracted before averaging. This gives `G(0) = 1`, consistent
with the Anderson-disorder curves in the
[authors' archive](https://archive.materialscloud.org/records/8z7j4-hfb81).
The archived curves alone do not specify the full subtraction
procedure. For the ensemble subtraction written in Eq. (4), use
`--centering ensemble`. It subtracts the square of the ensemble
mean of `X_s = C_s / sigma_s` from the average pair product,
retaining the additive term `Var_seeds(mean_sites(X_s))` at every
radius. Both conventions use population variances. Constant maps
have undefined normalized correlation and are reported as errors.

The script uses a periodic FFT per seed on the saved maps, without
reconstructing eigenstates or rerunning the marker calculation. The
output is the unshifted numerical correlation. Fits of the correlation
length or subtraction of a fitted long-distance offset can be
performed separately.
