# Tutorial — simulating SPR curves with this code

Written for students in an **experimental** SPR lab who want to compare their measurements with a simple simulation.
No programming background is assumed; basic Python helps.

> This is a learning project, not validated lab software. Check the results against your own understanding of the
> physics, and against WinSpall or another program if you can.

## 1. What the code can do

| You want to … | Use |
|---|---|
| Simulate a reflectance curve $R(\theta)$ for prism / Au / layer(s) / air or liquid | `notebooks/00_quickstart_simulation.ipynb` |
| See how Au thickness changes the depth of the dip | notebook 00, section 2 |
| Convert a measured angle shift into an (effective) layer thickness | notebook 00, section 4 |
| Estimate the bulk sensitivity (deg/RIU) of your chip | notebook 00, section 5 |
| Get $n, k$ of a thin film from a UV-Vis absorbance spectrum (Kramers–Kronig) | `notebooks/01_kramers_kronig_AgrGO.ipynb` + your data |
| Compare measured resonance shifts with the simulation, SPP dispersion | `notebooks/02_spr_tmm_dispersion.ipynb` + your data |

## 2. Getting started

**Option A — Google Colab (nothing to install).**
Open <https://colab.research.google.com/github/fauzan-abd/b4-thesis/blob/main/notebooks/00_quickstart_simulation.ipynb>,
then *Runtime → Run all*. The first cell downloads the repository by itself.

**Option B — on your own computer.**
Install [Miniconda](https://docs.conda.io/en/latest/miniconda.html) (or Anaconda), then in a terminal:
```bash
git clone https://github.com/fauzan-abd/b4-thesis.git
cd b4-thesis
pip install -r requirements.txt
pytest -q                 # expected: "5 passed"
jupyter lab               # open notebooks/00_quickstart_simulation.ipynb
```

## 3. The smallest example

```python
import sys; sys.path.insert(0, "src")          # run from the repository folder
from spr_tools import n_bk7, load_nk_table, nk_interp, reflectance_p, resonance_angle
import numpy as np

lam = 632.8e-9                                    # wavelength in metres
au = load_nk_table("data/Au_Rosenblatt_2020_44nm.yml")
layers = [(nk_interp(lam, au), 40e-9),            # Au, 40 nm
          (1.9 + 0.02j, 5e-9)]                    # your layer: n + ik, thickness in metres
theta = np.linspace(40, 60, 2001)                 # angles inside the prism, deg
R = reflectance_p(theta, lam, n_bk7(lam), layers, n_sub=1.0)    # n_sub: air 1.0, water 1.333
print(resonance_angle(lam, n_bk7(lam), layers))   # (angle of the minimum, R_min)
```

Units: wavelength and thickness in **metres**, angles in **degrees**, optical constants as the complex index
$\tilde n = n + ik$ (if you have the permittivity, $\tilde n = \sqrt{\varepsilon}$).

## 4. Using your own measurements

Put your files in `data/local/` (this folder is never uploaded by git). Formats are in [`data/README.md`](data/README.md):

* `uvvis_absorbance.csv` — two columns `wavelength_nm, absorbance`, exported from the UV-Vis software.
* `spr_measured.csv` — one row per sample: `wavelength_nm, sample, d_grav_nm, theta_deg, Rmin`.

Then run notebook 01 (it writes `results/AgrGO_nk_KK_raw.csv`) and notebook 02. In notebook 01, set `THICKNESS`
to the thickness of the film that was measured in UV-Vis.

## 5. Things that often go wrong

1. **Wavelength on refractiveindex.info.** The page opens at **0.5876 µm**. Type your wavelength in **µm**
   (632.8 nm → `0.6328`, 405 nm → `0.405`) and check that $n, k$ change before copying them.
   (The thesis used Au $n, k$ at 0.5876 µm by mistake — see README.)
2. **Internal vs external angle.** The simulation angle is the angle **inside the prism** at the Au film.
   An SPR setup usually reads the angle of the rotation stage outside the prism; convert it with Snell's law at the
   entrance face of the prism (this depends on the prism shape) before comparing, or compare **angle shifts** only.
3. **Thickness from mass.** $d = m/(\rho A)$ assumes a uniform, dense layer covering exactly area $A$. Spray-coated
   or drop-cast layers are usually porous or patchy, so the optical (effective) thickness can be much smaller.
4. **Beer–Lambert for films.** $k = 2.303 A \lambda / (4\pi d)$ ignores reflection and scattering, so $k$ (and
   $n$ from Kramers–Kronig) are effective values, and they scale with the $d$ you assume.
5. **405 nm.** Au absorbs strongly below ~500 nm, so the SPR dip of Au itself is very broad there. A broad dip at
   405 nm is mostly due to Au, not to the layer on top.
6. **$R_{min}$.** The depth of the dip depends on the Au thickness, roughness and scattering. A flat-layer model
   reproduces the angle better than $R_{min}$.
7. **Polarisation.** The code is for p-polarised light (TM), the one that excites surface plasmons.

## 6. How it works (short)

Each layer $j$ (thickness $d_j$, permittivity $\varepsilon_j = \tilde n_j^2$) has
$k_{z,j} = \sqrt{\varepsilon_j k_0^2 - k_x^2}$ with $k_x = k_0 n_p \sin\theta$, and a 2×2 characteristic matrix with the
TM admittance $q_j = k_{z,j}/\varepsilon_j$. Multiplying the matrices gives the reflection coefficient $r_p$ and
$R = |r_p|^2$ (Born & Wolf; Raether, *Surface Plasmons*, 1988). The resonance is the angle where $k_x$ matches the
surface-plasmon wave vector, which shows up as the minimum of $R$. The tests in `tests/` check the code against the
Fresnel formula and the plasmon dispersion of a thick Au film.

Questions or mistakes: open an issue on GitHub.
