# Convection Zone Interpolator

This repository contains two Python scripts for interpolating convection zone properties from a pre-computed stellar model grid:

- `script/grid_interpolation.py`: core interpolation functions for mapping between mass/age/metallicity and Teff/logg.
- `script/batch_interpolation.py`: an example of batch processing of an input spreadsheet and export of interpolated results.

## Repository Structure

- `script/`
  - `grid_interpolation.py`
  - `batch_interpolation.py`
- `dat/`
  - `convection_zone_grid.csv`
- `fig/`
  - `teff_logg_evolution.png` (figure showing interpolation coverage and range limits)
- `requirements.txt`
- `README.md`

## `grid_interpolation.py`

### Main functions

#### `interpolate_by_mass_age_Z(mass, age, Z, data)`
Interpolates effective temperature, surface gravity, and convection zone fraction from stellar mass, age, and metallicity.

- `mass` (float): stellar mass in solar masses.
- `age` (float): stellar age in Gyr.
- `Z` (float): absolute metallicity.
- `data` (DataFrame): grid data loaded from `convection_zone_grid.csv`.

Returns a tuple:
- `Teff` (float): interpolated effective temperature in K.
- `logg` (float): interpolated surface gravity.
- `fcz` (float): interpolated convection zone fraction.

#### `interpolate_by_mass_age_FeH(mass, age, FeH, data)`
Same as `interpolate_by_mass_age_Z`, except metallicity is provided as `[Fe/H]`.

- `FeH` (float): metallicity in dex relative to solar.

#### `interpolate_by_Teff_logg_Z(Teff, logg, Z, data)`
Interpolates stellar mass, age, and convection zone fraction from effective temperature, surface gravity, and metallicity.

- `Teff` (float): effective temperature in K.
- `logg` (float): surface gravity.
- `Z` (float): absolute metallicity.

Returns a tuple:
- `best_mass` (float): estimated stellar mass in solar masses.
- `final_age` (float): estimated age in Gyr.
- `final_fcz` (float): interpolated convection zone fraction.

#### `interpolate_by_Teff_logg_FeH(Teff, logg, FeH, data)`
Same as `interpolate_by_Teff_logg_Z`, but accepts `[Fe/H]` instead of absolute `Z`.

#### `interpolate_f_cz(input='MaZ', *args)`
Wrapper function that reads grid data and dispatches to the correct interpolation routine.

Supported `input` values:
- `'MaZ'`: expects `mass, age, Z` and returns `(Teff, logg, fcz)`.
- `'tgZ'`: expects `Teff, logg, Z` and returns `(mass, age, fcz)`.
- `'Mam'`: expects `mass, age, FeH` and returns `(Teff, logg, fcz)`.
- `'tgm'`: expects `Teff, logg, FeH` and returns `(mass, age, fcz)`.

### Data loading

`interpolate_f_cz()` loads grid data from:

- `./week10/dat/convection_zone_grid.csv`

If the file cannot be loaded, a `ValueError` is raised.

## `batch_interpolation.py`

This script, which is an example, reads an Excel spreadsheet of stellar parameters and applies interpolation to each row.

### Function

#### `batch_interpolation(input_file, output_file)`

- `input_file` (str): path to an Excel file containing columns like `mass`, `Fe_h`, `logg`, `teff`, `age`, `id`, `source`, and `gaia_dr3_id`.
- `output_file` (str): path to save the interpolated CSV results.

The script performs two interpolations for each row:

1. `interpolate_f_cz('Mam', star_mass, age, metallicity)`
   - returns `Mam_teff`, `Mam_logg`, `Mam_fcz`
2. `interpolate_f_cz('tgm', teff, log_g, metallicity)`
   - returns `tgm_mass`, `tgm_age`, `tgm_fcz`

The output file includes original input columns and interpolated values:

- `Mam_teff`
- `Mam_logg`
- `Mam_fcz`
- `tgm_fcz`
- `tgm_mass`
- `tgm_age`

### Example usage

This can be found in `batch_interpolation.py` and the `if __name__ == "__main__":` block of `grid_interpolation.py`. The latter demonstrates how to call `interpolate_f_cz()` directly with hardcoded parameters.

```python
if __name__ == "__main__":
    data = read_convection_zone_data('./week10/dat/convection_zone_grid.csv')
    if data is not None:
    # Define input parameters for interpolation
    Teff = 5900  # K
    logg = 4.24  # cm/s^2
    Z = 0.014    # Metallicity

    try:
        # Perform interpolation to get convection zone values
        mass, age, fcz = interpolate_by_Teff_logg_Z(Teff, logg, Z, data)
        print(f"Interpolated values for Teff: {Teff} K, logg: {logg} cm/s^2, Z: {Z}:")
        print(f"Stellar Mass: {mass} M_sun")
        print(f"Stellar Age: {age} Gyr")
        print(f"Convection Zone Fraction (fcz): {fcz:.4f}")
    except ValueError as e:
        print(e)
```

## Interpolation range and failure modes

The interpolation routines are limited by the grid coverage in `convection_zone_grid.csv`. If an input parameter lies outside the available range, the code may raise a `ValueError` or return `NaN` values. For mass, age, and metallicity, the grid covers a specific range of $[0.85M_\odot, 1.15M_\odot] \times [0.1~\mathrm{Gyr}, \text{End of Main Sequence}] \times [10^{-0.4}Z_{\odot}, 10^{0.4}Z_{\odot}]$.

<img src="fig/teff_logg_evolution.png" alt="Interpolation Region"> 

For $\log g$ and $\mathrm{Teff}$, the figure above illustrates the valid interpolation region (the red dots are from real data from Bedell et al. 2018). In practice:

- age, mass, metallicity, `Teff`, or `logg` outside the grid may fail (shown as hollow red circles in the figure)
- exact grid points are handled directly when available
- linear interpolation is used between nearby grid values
- when a set of effective temperature and surface gravity corresponds to multiple grid points (e.g., due to different ages and masses), the code only returns the best match (one of the possible solutions) based on proximity in the parameter space, which should be noted as a limitation.

