# b4-thesis — SPR of Ag/rGO layers on Au: optical constants and Kretschmann simulation

Code from my undergraduate (S1/B4) thesis in physics at Universitas Gadjah Mada:
surface plasmon resonance (SPR) in the Kretschmann configuration, prism / Au (40 nm) / Ag/rGO / air,
at 632.8 nm and 405 nm. Only the code is published here; the measured data are not included (see `data/README.md`).

**About this code.** The research of my thesis was experimental (synthesis, characterisation and SPR measurements). This code is a side project that I did as a hobby. I wrote it to learn computational physics and added it to the thesis as a supporting calculation. It has known shortcomings (listed below) and has only been checked with the tests in `tests/`. Use it as a learning tool and check the results yourself. Corrections and suggestions are welcome.

**New to this?** Start with [TUTORIAL.md](TUTORIAL.md) and
[`notebooks/00_quickstart_simulation.ipynb`](notebooks/00_quickstart_simulation.ipynb), which runs without any data
([open in Google Colab](https://colab.research.google.com/github/fauzan-abd/b4-thesis/blob/main/notebooks/00_quickstart_simulation.ipynb)).

## Contents

| Path | Content |
|---|---|
| `src/spr_tools.py` | Transfer matrix method (p-polarisation), resonance-angle search, BK7 Sellmeier, refractiveindex.info table reader, Beer–Lambert extinction coefficient, Kramers–Kronig (principal value by singularity subtraction) |
| `tests/` | Checks against the Fresnel coefficient $r_p$, the surface-plasmon wave vector of thick Au, BK7 at 587.6 nm, and an analytic Lorentz oscillator for the Kramers–Kronig transform |
| `notebooks/00_quickstart_simulation.ipynb` | Simulate SPR curves for your own sample: Au thickness, added layers, effective thickness from a measured shift, bulk sensitivity, 632.8 vs 405 nm (no data needed) |
| `notebooks/01_kramers_kronig_AgrGO.ipynb` | $n, k$ from UV-Vis absorbance (Beer–Lambert + Kramers–Kronig), with sensitivity to thickness and extrapolation |
| `notebooks/02_spr_tmm_dispersion.ipynb` | Reflectance vs angle, comparison with measured resonance shifts (equivalent layer thickness), SPP dispersion |
| `original/` | The two notebooks as used in the thesis (comments in Indonesian; data removed) |
| `data/` | Public Au optical constants; description of the expected local data files |
| `TUTORIAL.md` | How to use the code, for students in an experimental SPR lab |

```bash
pip install -r requirements.txt
pytest -q                                   # runs without any measured data
# put your data in data/local/ (see data/README.md), then
cd notebooks && jupyter nbconvert --to notebook --execute --inplace 01_*.ipynb 02_*.ipynb
```

## Changes with respect to the thesis code (`original/`)

1. **Kramers–Kronig principal value.** The thesis code removes the singular point and integrates the rest with Simpson's rule.
   That is not a principal value: for a test Lorentz oscillator the error in $n$ is ≈ 0.26.
   The new version subtracts the singularity and adds its integral analytically (error ≈ 0.004).
2. **Au optical constants at the right wavelength.** The thesis value $0.24551 + 2.904i$ is the Rosenblatt (44 nm) dataset of
   refractiveindex.info read at **587.6 nm** (the default wavelength on the website), not at 632.8 nm, where the same dataset
   gives $0.1825 + 3.3756i$. The bare-film resonance angle moves by about 1.2° (45.2° → 44.1° with a BK7 prism).
   The cleaned code interpolates the table at each wavelength.
3. **Au dispersion.** The analytic $n_{Au}(\lambda)$ in `Kurva_Dispersi.ipynb` gives $n$ ≈ 2.5–4.2 in the visible,
   which is not like gold; the dispersion curve now uses the tabulated data.
4. **Prism index.** Fixed 1.51 → BK7 Sellmeier (1.515 at 632.8 nm, 1.530 at 405 nm).
5. **Ag/rGO index.** Constant → wavelength dependent, from the Kramers–Kronig table.

## Limitations

* $k$ from Beer–Lambert needs the layer thickness, so $n, k$ from Kramers–Kronig depend on it directly.
  For a spray-coated layer that is porous or does not cover the surface uniformly, the gravimetric thickness is not the
  optical thickness, and the resulting $n, k$ and fitted thicknesses are **effective** values of an equivalent uniform layer.
* The flat-layer model has no roughness or scattering, so it does not reproduce changes of the reflectance minimum well.
* The Kramers–Kronig result depends on the extrapolation of $k$ outside the measured range (tested in notebook 01).

## Licence

Code: MIT (`LICENSE`). Au data: CC0 (refractiveindex.info).
