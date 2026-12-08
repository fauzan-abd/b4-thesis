# Data

Only public reference data are included here:

* `Au_Rosenblatt_2020_44nm.yml` — optical constants of a 44 nm Au film,
  G. Rosenblatt *et al.*, *Phys. Rev. X* **10**, 011071 (2020), from the
  [refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database) (CC0).

The measured data of the thesis are **not** included. To run the notebooks, put your own files in `data/local/`
(this folder is ignored by git):

| File | Columns | Used by |
|---|---|---|
| `uvvis_absorbance.csv` | `wavelength_nm, absorbance` (base-10 absorbance; lines starting with `#` are ignored) | notebook 01 |
| `spr_measured.csv` | `wavelength_nm, sample, d_grav_nm, theta_deg, Rmin` (one row per sample; the bare Au film is `baseline` with empty `d_grav_nm`) | notebook 02 |
