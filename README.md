# dg-waveguides-web

Web page that simulates electromagnetic waves in 2D waveguides, a straight guide and guides
with a bend, with or without irises, live in the browser, with the leapfrog isogeometric
discontinuous Galerkin (DG) scheme with the `varstar` discretization of the Hodge operators,
or with the locally implicit scheme in the guides with the iris, and the centered or the
upwind numerical flux.

The matrices of the scheme are assembled in MATLAB, with GeoPDEs and the codes of
`geopdes_phd`, for a catalog of cases (geometry, mesh and degree). The browser loads one
case and runs the time loop, which is a line by line copy of the MATLAB solver: there is no
assembly and no factorization of sparse matrices in the browser, because the Hodge matrices
of the `varstar` scheme are Kronecker products of univariate matrices.

The page, *Guide a wave*, shows the field in the guide and the energy in the guide, and at
the end the power transmitted and reflected. The guide starts at rest and the incident wave
is a continuous wave switched on by a ramp of four periods; the simulation starts with the
button *Run*. The patches and the mesh of every case are drawn apart from the field, with a zoom on the
window of the iris.

Author: Angel Pita da Veiga Ramonde, Universidade de Santiago de Compostela. The page uses
the palette of the Grupo de Enxeñaría Matemática and the logos of the USC, CITMAga and mat+i
(`img/`).

## Model

Maxwell's equations in 2D (E<sub>x</sub>, E<sub>y</sub>, H<sub>z</sub>) in a parallel-plate
waveguide of width 1 with PEC walls, in vacuum. The guide is split into patches, conforming
inside each patch and discontinuous across the interfaces. E is a primal 1-form, H a dual
0-form, D a dual 1-form and B a primal 2-form. The ports carry the TEM mode, whose
admittance does not depend on the frequency: the entry port injects the continuous
wave and both ports absorb the outgoing TEM mode.

An iris is a pair of PEC plates across the entry feed, which leave a window in the middle;
two irises make a resonant cavity between them. The mesh is refined around the irises with
the funnel geometry of the guide with one iris of `geopdes_phd` (`iris_feed_2D`): on each
side of an iris, a trapezoid goes from the width of the guide to the window, between two
strips that end on the plates, and a centre goes on to the window. The window of every iris
and its two neighbours, the centres, are the implicit patches of the locally implicit scheme
of Dolean, Fahs, Fezoui and Lanteri, as in `solver_waveguide_li_mp_varstar` of
`geopdes_phd`, which advances them with the Crank-Nicolson rule and the other patches with
the leapfrog scheme; their elements are refined towards the edges of the window. The time
step is then limited by the explicit patches around the iris, and it is larger than that of
the leapfrog scheme for thin plates. The implicit system is solved by the conjugate gradient
method in the inner product of the mass matrix, without assembling it, and the penalty of
the jumps of H of the upwind flux inside the implicit patches, of low rank, is inverted with
the Woodbury formula.

## Structure

| Folder | Contents |
|---|---|
| `index.html`, `js/app.js`, `img/` | Page and user interface, and incident waves |
| `js/varstar2d.js` | Reading of the cases and time loops of the leapfrog and locally implicit `varstar` schemes |
| `js/render.js` | Drawing of the fields on the curved patches, of the patches and the mesh, and of the time series (Canvas 2D) |
| `data/` | Catalog of cases: `cases.json` and one binary file per case |
| `tests/check.html` | Check of the time loop in JavaScript against the MATLAB solver |
| `matlab/solvers/` | 2D waveguide with TEM ports: leapfrog (`solver_waveguide_transient_mp_2D_varstar`) and locally implicit (`solver_waveguide_li_mp_2D_varstar`) schemes |
| `matlab/utils/` | Geometry of the guides (`guide_geometry`, `iris_feed_2D`), matrices of the TEM ports (`port_tem_2D`), step of the locally implicit scheme (`li_setup_2D_varstar`, `li_step_2D_varstar`), largest stable time step against the upwind weight (`max_time_step_varstar`, `max_time_step_li_varstar`), data to plot the fields (`web_vis_data`) and export of a case (`write_web_case`) |
| `matlab/experiments/` | Check of the solver (`main_guide_check`), generation of the catalog (`main_web_cases`, `main_web_iris_cases`) and references of the check page (`main_web_reference`) |

## Cases

- Straight guide of length 8, split in 4 patches, with element sizes h = 1/2, 1/4, 1/8 and
  degrees p = 2, 3.
- Guides with a bend of 10 to 180 degrees, every 10 degrees, and inner radius 0.25, 1 or 2,
  between two straight feeds of length 4, with h = 1/4 and p = 3. The bend is split in patches
  of at most 90 degrees.
- Straight guide and guides with a bend of 90 and 180 degrees and inner radius 1, with one
  iris in the middle of an entry feed of length 4 or two irises 2.5 apart in the middle of an
  entry feed of length 6, plates of thickness 0.02, 0.05 or 0.15 and windows of width 0.2 to
  0.7, every 0.1: h = 1/4 along the feeds, 1/8 across the guide, refined around the irises,
  and p = 3.

For each case, `max_time_step_varstar` computes the largest stable time step for several
weights α of the upwind penalties (α = 0 is the centered flux), from the spectral radius of
the amplification matrix of the leapfrog step with the terms of the ports. In the guides
with the iris, larger, `max_time_step_li_varstar` finds it for the leapfrog and the locally
implicit schemes from the growth of the energy in 600 steps from random initial data. The page interpolates these tables, and the time step is chosen as a fraction of them.

## Regenerating the data

The MATLAB codes need GeoPDEs 3.4.2, the NURBS toolbox 1.4.3 and the repository
`geopdes_phd` in the path. From the `matlab` folder:

```matlab
setup_paths('/path/to/geopdes_phd')   % or just setup_paths if already in the path
cd experiments
main_web_cases        % writes ../../data/case_*.bin and ../../data/cases.json
main_web_iris_cases   % writes ../../data/case_*_n*_t*_d*.bin
main_web_reference    % writes ../../tests/reference.json and reference_li.json
```

## Running locally

The page must be served over HTTP, for instance with

```bash
python -m http.server 8000
```

and opened at `http://localhost:8000/`. The check against MATLAB is at
`http://localhost:8000/tests/check.html`.
