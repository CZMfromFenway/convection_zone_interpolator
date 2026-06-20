'''
This script performs batch interpolation of the f_cz values for a range of stellar parameters (mass, Z, log_g, teff) and saves the interpolated results to a new CSV file.
First, read the full_star_data.xlsx file and extract the relevant columns (star_mass, Z, log_g, teff, log_f_cz) into a pandas DataFrame. Then, for each unique combination of star_mass and Z, perform interpolation of log_f_cz values across the range of log_g and teff values. Finally, save the interpolated results to a new CSV file for further analysis or plotting.
'''

import pandas as pd
import numpy as np
import os
from grid_interpolation import interpolate_f_cz

def batch_interpolation(input_file, output_file):
    # Step 1: Read the data from the Excel file
    data = pd.read_excel(input_file)

    # Prepare a list to store the interpolated results
    Mam_fczs = []
    Mam_teffs = []
    Mam_loggs = []

    tgm_fczs = []
    tgm_masses = []
    tgm_ages = []


    # Step 2: Perform interpolation for each row of data
    for index, row in data.iterrows():
        star_mass = row['mass']
        metallicity = row['Fe_h']
        log_g = row['logg']
        teff = row['teff']
        age = row['age']

        # Perform interpolation
        try:
            Mam_teff, Mam_logg, Mam_fcz = interpolate_f_cz('Mam', star_mass, age, metallicity)
            tgm_mass, tgm_age, tgm_fcz = interpolate_f_cz('tgm', teff, log_g, metallicity)
        except ValueError as e:
            print(f"Interpolation error for {row['id']} {row['source']}: {e}")
            Mam_teff, Mam_logg, Mam_fcz = np.nan, np.nan, np.nan
            tgm_mass, tgm_age, tgm_fcz = np.nan, np.nan, np.nan
        Mam_fczs.append(Mam_fcz)
        Mam_teffs.append(Mam_teff)
        Mam_loggs.append(Mam_logg)
        tgm_fczs.append(tgm_fcz)
        tgm_masses.append(tgm_mass)
        tgm_ages.append(tgm_age)

    # Step 3: Save the interpolated results to a new CSV file
    interpolated_df = pd.DataFrame({
        'gaia_dr3_id': data['gaia_dr3_id'],
        'source': data['source'],
        'id': data['id'],
        'teff': data['teff'],
        'logg': data['logg'],
        'age': data['age'],
        'mass': data['mass'],
        'Fe_H': data['Fe_h'],
        'Mam_teff': Mam_teffs,
        'Mam_logg': Mam_loggs,
        'Mam_fcz': Mam_fczs,
        'tgm_fcz': tgm_fczs,
        'tgm_mass': tgm_masses,
        'tgm_age': tgm_ages
    })
    interpolated_df.to_csv(output_file, index=False)

if __name__ == "__main__":
    local_path = os.path.dirname(os.path.abspath(__file__))
    input_file = os.path.join(local_path, '..', 'dat', 'full_star_data.xlsx')  # Path to the input Excel file
    output_file = os.path.join(local_path, '..', 'output', 'interpolated_results.csv')  # Path to the output CSV file
    batch_interpolation(input_file, output_file)