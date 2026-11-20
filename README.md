# dg-waveguides-web

Web page that simulates electromagnetic pulses in 2D waveguides, a straight guide and
guides with a bend, live in the browser, with the leapfrog isogeometric discontinuous
Galerkin (DG) scheme with the `varstar` discretization of the Hodge operators, and the
centered or the upwind numerical flux.

The matrices of the scheme are assembled in MATLAB, with GeoPDEs and the codes of
`geopdes_phd`, for a catalog of cases (geometry, mesh and degree). The browser loads one
case and runs the time loop, which is a line by line copy of the MATLAB solver: there is no
assembly and no factorization of sparse matrices in the browser, because the Hodge matrices
of the `varstar` scheme are Kronecker products of univariate matrices.

## Model

Maxwell's equations in 2D (E<sub>x</sub>, E<sub>y</sub>, H<sub>z</sub>) in a parallel-plate
waveguide of width 1 with PEC walls, in vacuum. The guide is split into patches, conforming
inside each patch and discontinuous across the interfaces. E is a primal 1-form, H a dual
0-form, D a dual 1-form and B a primal 2-form. The ports carry the TEM mode, whose
admittance does not depend on the frequency: the entry port injects a modulated gaussian
pulse and both ports absorb the outgoing TEM mode.

## Structure

| Folder | Contents |
|---|---|
| `index.html`, `js/app.js` | Page and user interface |
| `js/varstar2d.js` | Reading of the cases and time loop of the leapfrog `varstar` scheme |
| `js/render.js` | Drawing of the fields on the curved patches and of the time series (Canvas 2D) |
| `data/` | Catalog of cases: `cases.json` and one binary file per case |
| `tests/check.html` | Check of the time loop in JavaScript against the MATLAB solver |
| `matlab/solvers/` | `solver_waveguide_transient_mp_2D_varstar`: 2D waveguide with TEM ports |
| `matlab/utils/` | Geometry of the guides (`guide_geometry`), matrices of the TEM ports (`port_tem_2D`), largest stable time step against the upwind weight (`max_time_step_varstar`), data to plot the fields (`web_vis_data`) and export of a case (`write_web_case`) |
| `matlab/experiments/` | Check of the solver (`main_guide_check`), generation of the catalog (`main_web_cases`) and reference of the check page (`main_web_reference`) |

## Cases

- Straight guide of length 8, split in 4 patches, with element sizes h = 1/2, 1/4, 1/8 and
  degrees p = 2, 3.
- Guides with a bend of 10 to 180 degrees, every 10 degrees, and inner radius 0.25, 1 or 2,
  between two straight feeds of length 4, with h = 1/4 and p = 3. The bend is split in patches
  of at most 90 degrees.

For each case, `max_time_step_varstar` computes the largest stable time step for several
weights α of the upwind penalties (α = 0 is the centered flux), from the spectral radius of
the amplification matrix of the leapfrog step with the terms of the ports. The page
interpolates this table, and the time step is chosen as a fraction of it.

## Regenerating the data

The MATLAB codes need GeoPDEs 3.4.2, the NURBS toolbox 1.4.3 and the repository
`geopdes_phd` in the path. From the `matlab` folder:

```matlab
setup_paths('/path/to/geopdes_phd')   % or just setup_paths if already in the path
cd experiments
main_web_cases        % writes ../../data/case_*.bin and ../../data/cases.json
main_web_reference    % writes ../../tests/reference.json
```

## Running locally

The page must be served over HTTP, for instance with

```bash
python -m http.server 8000
```

and opened at `http://localhost:8000/`. The check against MATLAB is at
`http://localhost:8000/tests/check.html`.
