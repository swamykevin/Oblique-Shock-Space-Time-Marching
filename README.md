# Oblique Shock: Space Marching vs Time Marching (MATLAB)

This repository compares two finite-difference solutions of steady, inviscid,
two-dimensional supersonic flow over a compression wedge:

- **Space marching:** the steady Euler x-fluxes are marched downstream with a
  body-fitted MacCormack predictor-corrector method.
- **Pseudo-time marching:** the unsteady Euler equations are advanced in
  pseudo-time until their steady residual is small.

Both methods use the same perfect-gas model, mapped wedge geometry, pressure
sensor/artificial dissipation, freestream normalization, and post-processing.
The analytical weak oblique-shock solution is included as a reference.

## Run

```matlab
study = run_oblique_shock_comparison();
```

For a short development run:

```matlab
s.fastMode = true;
s.MachList = [2 3];
s.wedgeAngleListDeg = [4 8];
s.representativeMach = 3;
s.representativeThetaDeg = 12;
study = run_oblique_shock_comparison(s);
```

The default sweep is:

```matlab
M_inf = [2.0 2.5 3.0 3.5 4.0];
wedge_angle_deg = [4 8 12 16 20];
```

Near-detached and detached cases are skipped automatically.

## Results

The driver creates and, by default, saves:

1. wedge angle versus shock angle for theory, space marching, and time
   marching;
2. downstream Mach number, pressure ratio, temperature ratio, and density
   ratio versus wedge angle;
3. the same four quantities versus upstream Mach number;
4. one required **2 x 3** contour figure per method, ordered as Mach,
   `u/Uinf`, `v/Uinf`, `p/pinf`, `T/Tinf`, and `rho/rhoinf`;
5. residual histories for both methods;
6. `oblique_shock_comparison.csv` and a MATLAB data file in `results/`.

The extracted numerical shock angle is obtained by fitting a line through the
largest pressure-gradient locations. Downstream ratios are spatial averages
behind that fitted line, away from the shock and wall.
The corresponding space- and pseudo-time contour panels use identical axis,
contour-level, and color limits with MATLAB's `jet` colormap.

## Method comparison and limitations

Space marching is efficient because a steady supersonic problem is advanced
only downstream; it has no steady-state iteration. Its plotted residual is the
normalized conservative-flux change between adjacent x stations. It requires
the streamwise Mach number `u/a` to remain greater than one and therefore must
not be used for detached shocks or cases with a subsonic streamwise region.

Pseudo-time marching is more general and reports normalized conservative-state
updates versus iteration. It is more expensive but is not tied to a globally
supersonic x direction. In this repository it is still configured for attached
weak-shock cases and a steady solution.

Shock angle and downstream quantities are grid-sensitive because a
MacCormack scheme with artificial dissipation spreads the shock across several
cells. Use a grid-refinement study before treating values as publication data.

## Main files

- `run_oblique_shock_comparison.m` - one-command study driver
- `src/solveObliqueSpaceMarching.m` - steady x-marching solver
- `src/solveObliqueTimeMarching.m` - pseudo-time solver entry point
- `src/runObliqueSweep.m` - Mach/angle sweep and common result table
- `src/plotSixContours.m` - prescribed 2 x 3 normalized contour layout
- `tests/run_tests.m` - MATLAB unit/smoke tests

Requires MATLAB R2021b or newer. No add-on toolbox is required.

## Current comparison settings

This updated comparison package uses the same requested parameter grid for both numerical methods:

```matlab
Mach = [2.0 2.5 3.0 3.5 4.0];
DeflectionAngleDeg = [4 8 12 16 20];
```

For each case, the package compares **x-space marching** with **pseudo-time marching**. The physical problem is not itself a marching method: the space branch is a steady downstream march, while the time branch uses artificial/pseudo-time iterations to converge to the steady Euler solution.

The comparison plots use `jet`, and each paired space/time contour field uses the same axis and color limits. Console diagnostics use matching Continuity, X-Momentum, Y-Momentum, Energy, and `Rmax` labels.
