# Blanchard 2011 Pelagic Size-Spectrum Model

An R implementation of the **pelagic-only** subsystem of the Blanchard et al. (2011) coupled benthic-pelagic dynamic size-spectrum model, with several modifications and extensions described below.

> Blanchard, J.L., Law, R., Castle, M.D. & Jennings, S. (2011). Coupled energy pathways and the resilience of size-structured food webs. *Theoretical Ecology* **4**(3): 289–300. [doi:10.1007/s12080-010-0078-9](https://doi.org/10.1007/s12080-010-0078-9)

The benthic detritivore spectrum, detritus pool, and benthic-pelagic coupling are all omitted from this implementation
## Files

```
case_study4_code.Rproj      RStudio project file
mvf_pelagic.R                Main model code (run_pelagic, plot_results)
parameters.xlsx              All model parameters (one sheet, "Parameters")
example_run.R                Wrapper script demonstrating example use
pelagic_diagnostics.png      Default diagnostic plot from mvf_pelagic.R
example_no_fishing.png       Diagnostic plot from example_run.R scenario 1
example_yield_vs_delta.png   Yield-vs-selectivity plot from scenario 2
```

## Quick start

Open `case_stud4_code.Rproj` in RStudio (or set the working directory to this folder), then:

```r
# Run the model with default parameters from parameters.xlsx
source("mvf_pelagic.R")
res <- run_pelagic()
plot_results(res, "pelagic_diagnostics.png")
```

This produces `pelagic_diagnostics.png` showing the predator counts spectrum at three time points, total biomass through time, total catch through time, and the final biomass size spectrum.

For a wrapper demonstrating no-fishing vs fishing-with-delta-sweep:

```bash
Rscript example_run.R
```

## Required R packages

- `readxl` — for reading parameters.xlsx
- `openxlsx` — only needed if using `run_with_overrides()` in `example_run.R`

```r
install.packages(c("readxl", "openxlsx"))
```

## Model formulation

### State variable

The model uses `Ntilde[i]` = number of individuals per cubic metre in size bin *i* (units m⁻³)

This is the conventional density-per-mass spectrum N(m) (units m⁻³ g⁻¹) multiplied by the bin width: `Ntilde[i] = N(m_i) * dm[i]`. All integrals over the spectrum become simple sums over bins.

### Equations

For each predator size bin (`m >= m_P_min`):

```
d Ntilde[i]/dt =   (G[i-1] / dm[i-1]) * Ntilde[i-1]    advection in (growth)
                 - (G[i]   / dm[i]  ) * Ntilde[i]      advection out
                 - D_tot[i] * Ntilde[i]                mortality
```

with a recruitment-flux boundary at the smallest predator bin:

```
d Ntilde[i_Pmin]/dt = R(t)
                    - (G[i_Pmin] / dm[i_Pmin]) * Ntilde[i_Pmin]
                    - D_tot[i_Pmin] * Ntilde[i_Pmin]
```

where:

- `F_P(m) = A_P * m^alpha_P * sum_j Phi[i,j] * m_j * Ntilde_j` — feeding rate
- `G_P(m) = (1 - R_alloc(m)) * K_P * (1 - E_P) * F_P` — somatic growth
- `r_P(m) = R_alloc(m) * (1 - E_P) * F_P` — reproductive output per fish
- `R(t)   = (eps_recruit / m_P_min) * sum_i r_P[i] * Ntilde[i]` — recruitment flux
- `D_tot  = D_pred + D_O + F_fishing` — total per-capita mortality

### Modifications from the original Blanchard 2011 paper

- **Sigmoidal reproductive allocation `R_alloc(m)`** replaces the constant `R_P = 0.2` of the paper. Allocation rises from ~0 at `m_P_min` to ~1 at `m_max` along a logistic curve in log-mass:
  ```
  R_alloc(m) = 1 / (1 + exp(-repro_steep * (log_m - log_half) / log_range))
  ```
  controlled by `repro_steep` (steepness) and `m_half` (50% allocation size).
- **Recruitment is treated as a flux** into the smallest predator bin rather than a Dirichlet boundary. This avoids the division-by-zero blowups that the original boundary form is prone to.
- **Arrhenius temperature scaling** is applied to the encounter rate (`F_P` and `D_pred`) and separately to the intrinsic + senescence mortality `D_O`. With `T_celsius = T_ref_celsius` (default 15°C) the scaling is exactly 1 and the model behaves identically to the un-scaled version.
- **Optional fishing mortality** with sigmoidal size-selectivity:
  ```
  S(m) = 1 / (1 + (m / m_fishing_50)^(-delta_fishing))
  F_fishing(m) = F_max * S(m)
  ```
  Set `F_max = 0` (the default) to disable fishing entirely.

### Numerics

- First-order upwind finite-volume scheme on a logarithmic size grid
- Semi-implicit treatment of advection-out and mortality
- Forward sweep through size bins each time step
- Default time step: 1/365 yr

## Parameters

All 30 parameters are stored in `parameters.xlsx` (sheet "Parameters") with columns Parameter, Value, Units, Description.

### Grid and time

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `m_min` | 1e-12 | g | Lower edge of plankton spectrum |
| `m_P_min` | 1e-3 | g | Boundary between plankton and predators |
| `m_max` | 1e6 | g | Top of predator size range |
| `n_w` | 200 | (integer) | Number of log-spaced bins |
| `t_max` | 100 | yr | Simulation length |
| `dt` | 1/365 | yr | Time step |
| `output_interval` | 60 | (integer) | Save spectrum every N steps |

### Plankton resource

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `c_plankton` | 0.3 | (varies) | Prefactor: N_pp(m) = c * m^slope |
| `plankton_slope` | -2 | (none) | Slope of resource spectrum |

### Initial condition

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `init_slope` | -2 | (none) | Initial predator log-log slope |
| `init_N0` | 3e5 | m⁻³ g⁻¹ | Density at m_P_min (matches plankton at the boundary) |

### Predation kernel

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `beta_log` | ln(100) | (none) | Preferred predator-prey log mass ratio |
| `sigma` | 1 | (none) | Width of log-normal prey selection |

### Pelagic predator energetics

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `omega_P` | 1 | (none) | Preference for pelagic prey (=1 in pelagic-only) |
| `A_P` | 640 | m³ yr⁻¹ | Volume search coefficient |
| `alpha_P` | 0.82 | (none) | Search-volume size exponent |
| `E_P` | 0.3 | (none) | Egestion fraction |
| `K_P` | 0.3 | (none) | Net growth conversion efficiency |
| `eps_recruit` | 1 | (none) | Egg-survival multiplier |

### Sigmoidal reproductive allocation

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `repro_steep` | 40 | (none) | Steepness of allocation sigmoid |
| `m_half` | 31.62 | g | Body mass at 50% allocation to reproduction |

### Mortality (intrinsic + senescence)

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `intrinsic_a` | 0.2 | yr⁻¹ | Coefficient of `m^intrinsic_b` term |
| `intrinsic_b` | -0.25 | (none) | Exponent of intrinsic term |
| `senesc_a` | 0.2 | yr⁻¹ | Coefficient of `(m/m_s)^senesc_b` term |
| `senesc_b` | 0.3 | (none) | Exponent of senescence term |
| `m_s` | 1e4 | g | Senescence onset size |

### Temperature scaling

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `T_celsius` | 15 | °C | Simulation temperature |
| `T_ref_celsius` | 15 | °C | Reference temperature where `f(T) = 1` |
| `Ea_feeding_predation` | 0.65 | eV | Activation energy for encounter rate |
| `Ea_other_mortality` | 0.65 | eV | Activation energy for D_O |

### Fishing

| Parameter | Default | Units | Notes |
|---|---|---|---|
| `F_max` | 0 | yr⁻¹ | Asymptotic fishing rate (0 = OFF) |
| `delta_fishing` | 3 | (none) | Selectivity sigmoid steepness |
| `m_fishing_50` | 1e3 | g | Body mass at 50% selectivity |

## Default behaviour

With default parameters, the model converges to a stable steady state with:

- Total pelagic biomass: ~1.36 g/m³
- Recruitment: ~4 × 10³ individuals/m³/yr
- Convergence by year ~30
- Spectrum cliff (driven by senescence) around m ≈ 10⁴ g
- A flat Sheldon-normalised spectrum across the small-to-medium predator range

## Running custom scenarios

The wrapper helper in `example_run.R`:

```r
res <- run_with_overrides(list(F_max = 1, delta_fishing = 5, t_max = 50))
```

writes a temporary copy of `parameters.xlsx` with the specified overrides, runs the model on it, and returns the result list — without modifying the original spreadsheet. This is the recommended pattern for sweeps and sensitivity analyses.

## Output structure

`run_pelagic()` returns a list with:

| Field | Description |
|---|---|
| `params` | All parameters used in the run |
| `grid` | Size grid (m, dm, du, i_Pmin, n_w) |
| `Ntilde` | Spectrum at each saved time step (n_w × n_save) |
| `t` | Times at which spectrum was saved |
| `R` | Recruitment time series |
| `biomass` | Total biomass time series |
| `yield` | Total catch time series |
| `Ntilde_pp` | Plankton spectrum (constant) |
| `F_fishing` | Fishing mortality vector by size |
| `Phi` | Predation kernel matrix |
| `pred_idx` | Indices of predator bins in the grid |

## License

Code: research / educational use. Refer to the original Blanchard et al. (2011) paper for the underlying model.
