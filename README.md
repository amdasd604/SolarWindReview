# Parker Solar Wind Models (isothermal and polytropic)

Numerical solutions of Parker's steady, spherically symmetric solar wind. The isothermal model is complete. The polytropic model is partly complete (see [Status](#status)).

**Author:** amdasd604 · **Course/context:** independent project, year-1 astrophysics + engineering · **Last updated:** 11/26/2026

> **AI assistance:** Code cleanup (comment removal, behavior verified unchanged), the comment log, and this README's scaffolding were produced with Claude's help. The physics, code, and design decisions are the author's; the justifications in the decision log are in the author's own words.

## Contents

| File | What it is |
|---|---|
| `parker_wind_clean.py` | Standalone isothermal model. Plots the family of solutions, transonic solutions at 1.0 / 1.5 / 2.0 MK, and density profiles. |
| `polytropic_wind_clean.py` | Menu-driven script: isothermal (copy of the above, plus a 3D dimensional family) and polytropic models. |
| `comments_extracted_raw.md` | Every original comment, verbatim, with original line numbers. |


## How to run

Requires Python 3, `numpy`, `scipy`, `matplotlib`.

```
python parker_wind_clean.py        # three figures, saved as PNGs
python polytropic_wind_clean.py    # interactive menu
```

Menu of `polytropic_wind_clean.py`:

| Choice | Then | Result |
|---|---|---|
| `0` (isothermal) → `0` | `0` = 3D dimensional, `1` = 2D dimensionless | Family of solutions (3D: energy surface at 1.5 MK, base density 5e-13 kg/m³) |
| `0` (isothermal) → `1` | none | Transonic solutions at 1.0 / 1.5 / 2.0 MK and density profiles |
| `1` (polytropic) → `0` | `0` = 3D, `1` = 2D | Family of solutions with a γ slider |
| `1` (polytropic) → `1` | none | Transonic solutions for γ = 1.0 to 1.45 with a temperature slider, then dimensionless temperature profiles |
| `1` (polytropic) → anything else → `1` | none | 3D surface of critical radius vs γ and T (**currently wrong, see Known issues #1**) |
| `1` (polytropic) → anything else → `0` | none | Not implemented |

## Model summary (as implemented)

Notation: `r_c` critical radius, `c_s` isothermal sound speed, `x = r/r_c`, `y = v/c_s` (`c_sc` in the polytropic case).

**Isothermal.** `c_s = sqrt(k_B T / (mu m_p))`, `r_c = G M / (2 c_s^2)`. Dimensionless ODE:

`dy/dx = 2 y (x - 1) / (x^2 (y^2 - 1))`

Energy integral `y^2 - 2 ln y - 4 ln x - 4/x = C`; the transonic solution passes through the critical point (1, 1), which gives `C = -3`. Density from mass conservation: `rho / rho_c = 1 / (y x^2)`.

**Polytropic** (`p ∝ rho^gamma`). Dimensionless energy integral `y^2/2 + (x^2 y)^(1-gamma) / (gamma - 1) - 2/x`, equal to `(5 - 3 gamma) / (2 (gamma - 1))` at the critical point. The slope of the transonic solution at (1, 1) is `((2 (1 - gamma)) + sqrt(10 - 6 gamma)) / (1 + gamma)`. A transonic wind at temperature `T` requires `T_esc (gamma - 1)/gamma <= T <= T_esc (gamma + 1)/(4 gamma)`, where `T_esc = mu m_p G M / (k_B R_s)`. At `gamma = 1` the equations reduce to the isothermal case.

Constants: `mu = 0.6`, `M_s = 1.9885e30 kg`, `R_s = 6.957e8 m`; `G`, `k_B`, `m_p` from `scipy.constants`.

## Status

- Isothermal: complete (family of solutions, transonic solutions, density profiles).
- Polytropic: family of solutions (3D and 2D with γ slider), transonic solutions with temperature slider, and temperature profiles work. The critical-radius surface is incorrect (Known issues #1). The "all stars" option is not implemented.

## Decision log

Each row is a design decision in the code. "Your note" comes from the original comments (full text in `comments_extracted_raw.md`). **Justification** is to be written by the author; rows marked `TODO` are not yet justified. IDs match `decision_questions.md`.

### A. Setup and shared choices

| ID | Decision | Where | Your note | Justification |
|---|---|---|---|---|
| A1 | SI units internally; convert to solar radii and km/s only for plotting | both files | "everything in SI units; converting only during plotting" | TODO |
| A2 | `G, k_B, m_p` from `scipy.constants`; `M_s` and `R_s` typed in | both files | Comment gives G = 6.6730e-11 | TODO |
| A3 | Mean molecular weight `mu = 0.6` | both files | "pure ionized hydrogen = 0.5; with some helium is around 0.6" | TODO |
| A4 | Dimensionless variables `x = r/r_c`, `y = v/c_s` | both files | "for simplicity" | TODO |
| A5 | Energy integral with `C = -3` through (1, 1) | `parker_wind_clean.py` | derivation on your paper notes | TODO |
| A6 | Contour levels and grid ranges for the family plot (`y` up to 3.0 in one file, 2.28 in the other) | both files | "determined by the old v(r) plots" | TODO |

### B. Isothermal solver

| ID | Decision | Where | Your note | Justification |
|---|---|---|---|---|
| B1 | ODE `dy/dx = 2y(x-1)/(x^2(y^2-1))` | `parker_iso` | "work I have on my papers" | TODO |
| B2 | Start 0.001 off the critical point with `y = x` (slope +1) | `isothermal_solutions` | "go close but not exactly 0/0" | TODO |
| B3 | `RK45`, `rtol = 1e-6`, `atol = 1e-10` | `isothermal_solutions` | "more accurate results" | TODO |
| B4 | Outer limit `x = 10`; inner limit at the solar surface `R_s / r_c` | `isothermal_solutions` | "goes to solar radius 70, where real data exists (Parker's probe)" | TODO |
| B5 | 500 output points (100 in the copy inside the polytropic file) | both files | "smooth plot instead of a lined default" | TODO |
| B6 | Temperatures 1.0 / 1.5 / 2.0 MK; 1 MK as representative | both files | "critical radius in most textbooks is around 7 solar radii"; "wind speed at 1 AU is around 400-410 km/s" | TODO |
| B7 | Density `rho/rho_c = 1/(y x^2)` | density plot | "as derived" | TODO |
| B8 | Subsonic arrays reversed before concatenation | density plot | "x goes from 0.99 down" | TODO |
| B9 | Plot limits (velocity axis 0 to 1000 km/s here, 0 to 500 in the other file; density 0.01 to 100) | both files | none | TODO |

### C. Isothermal 3D dimensional family (polytropic file only)

| ID | Decision | Where | Your note | Justification |
|---|---|---|---|---|
| C1 | Fixed `T = 1.5 MK` and base density `p_0 = 5e-13 kg/m^3` | `windType 0 → iOp 0 → dimension 0` | "measured variables required to graph this dimensionally" | TODO |
| C2 | `ln(rho_c) = ln(rho_0) - 2 r_c/R_s + 1.5` | same | "derived on page 19" | TODO |
| C3 | Energy surface `E = v^2/2 - GM/r + c_s^2 ln(rho)` | same | "so we know that E = ..." | TODO |

### D. Polytropic family of solutions

| ID | Decision | Where | Your note | Justification |
|---|---|---|---|---|
| D1 | Polytropic law instead of isothermal | whole branch | "adding a polytropic option" | TODO |
| D2 | Base sound speed `c_s0^2 = gamma k T/(mu m_p)` and base energy `E_0 = c_s0^2/(gamma-1) - GM/R_s` | `polytropic_surface_D`, `dimensionalize` | "page 18", "should be constant throughout" | TODO |
| D3 | `c_sc^2 = E_0 * 2(gamma-1)/(5-3 gamma)`, `r_c = GM/(2 c_sc^2)` | same | "page 20" | TODO |
| D4 | Dimensionless energy integral and `E_c = (5-3 gamma)/(2(gamma-1))` | `polytropic_surface_2D` | "page 16" | TODO |
| D5 | 3D slider range γ = 1.01 to 1.12 at 1.5 MK | 3D branch | "upper limit for a transonic wind at 1.5 MK is only 1.12" | TODO |
| D6 | Claim that the solar wind has γ ≈ 1.1 | 3D branch | "our solar system edges the limit with gamma around 1.1" | TODO |
| D7 | 2D slider range γ = 1.01 to 1.6 | 2D branch | "true physical limit to gamma is 1.5 due to gravity" | TODO |
| D8 | Contour levels `E_c + u^3/10` for `u = ±1, ±2, ±3` | `levels` | "kinda like the old levels list" | TODO |
| D9 | One `fig`, one `ax`; `ax.clear()` on slider change | 2D branch | "this allows me to do ax.clear() without clearing the slider" | TODO |

### E. Polytropic transonic solutions

| ID | Decision | Where | Your note | Justification |
|---|---|---|---|---|
| E1 | Polytropic ODE (unsimplified form) | `polytropic_ode` | "unsimplified version test" | TODO |
| E2 | Critical-point slope formula | `slope_at_crit` | "derived on pg 22" | TODO |
| E3 | Start 0.01 from the critical point along slope `S` (0.001 and slope 1 in the isothermal code) | `dimensionless_polytropic_solutions` | none | TODO |
| E4 | Integrate `x` from 0.03 to 400 | same | none | TODO |
| E5 | `LSODA`, `rtol = 1e-7`, `atol = 1e-8`, 200 points | same | none | TODO |
| E6 | Skip any γ with `S <= 0` or NaN | same | "shield if an invalid gamma enters" | TODO |
| E7 | Temperature window `T_min`, `T_max` and `gamma == 1` special case | `dimensionalize` | "shield where gamma is too high for the temperature" | TODO |
| E8 | γ list 1.0 to 1.45 in steps of 0.05, ten colors with repeats | `gammas` | none | TODO |
| E9 | Solve once in dimensionless form, re-dimensionalize on each slider change | `saved_data` | "without having to run solve_ivp a bunch of times" | TODO |
| E10 | Temperature slider 0.8 to 8 MK | `Slider` | "increase valmax to handle 1.5 = gamma" | TODO |
| E11 | Fixed x-axis 0 to 25 solar radii | `gamma_loopToPlot` | none | TODO |
| E12 | Temperature profile `(x^2 y)^(1-gamma)` on log-log axes | temperature plot | "formula for the temperature profile is ..." | TODO |

### F. Critical-radius surface and menu structure

| ID | Decision | Where | Your note | Justification |
|---|---|---|---|---|
| F1 | Closed-form `r_c(gamma, T)` over a grid | `want == 1` branch | "heavily used in the dimensionalized 3D and 2D plots" | TODO |
| F2 | Grid γ 1.0 to 1.5, T 0.8 to 8 MK; z-axis limited to `R_s`..`6e9 m` | same | "so that all non-transonic winds are not graphed" | TODO |
| F3 | One menu-driven script, with the isothermal code copied inside | `polytropic_wind_clean.py` | "all the code from the isothermal version" | TODO |
| F4 | Any menu entry other than 0 or 1 falls through to the critical-radius prompt | `else:` branches | none | TODO |


## References
E. N. Parker 1965 Dynamical Theory of The Wind (figures)
https://vikdhillon.staff.shef.ac.uk/teaching/phy213/phy213_molecular.html - for "mu"
Notes/pages mentioned is my own mathematical derivations; unfortunetly, they will not be provided in the directory