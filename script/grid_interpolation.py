'''
This script reads the convection zone data from the file 'convection_zone_grid.csv', which contains the grid points and corresponding values of the convection zone at a give set of stellar mass, age, metallicity, effective temperature, and log(g) values. The script then performs interpolation to estimate the convection zone values at a new set of input parameters. Finally, it prints the interpolated convection zone values (and other relevant parameters) for the specified input parameters.
'''

import numpy as np
import pandas as pd
from scipy.interpolate import griddata

def read_convection_zone_data(file_path):
    '''
    Reads the convection zone data from a CSV file and returns it as a DataFrame.
    Parameters:
    file_path (str): The path to the CSV file containing the convection zone data.
    Returns:
    DataFrame: A DataFrame containing the convection zone data.
    '''
    try:
        data = pd.read_csv(file_path)
        return data
    except Exception as e:
        print(f"Error reading the file: {e}")
        return None

def interpolate_by_mass_age_Z(mass, age, Z, data):
    '''
    Interpolates the convection zone value for the given input parameters.
    Parameters:
    mass (float): Stellar mass in solar masses.
    age (float): Stellar age in Gyr.
    Z (float): Stellar metallicity (Z).
    data (DataFrame): DataFrame containing the grid points and convection zone values.
    Returns:
    tuple: A tuple containing the interpolated convection zone value and other parameters (Teff, logg, fcz).
    '''
    # Convert Z to log scale for interpolation
    data['logZ'] = np.log10(data['Z'])
    logZ = np.log10(Z)

    # Check if mass and Z are grid points
    if mass in data['star_mass'].values and Z in data['Z'].values:
        exact_match = data[(data['star_mass'] == mass) & (data['Z'] == Z)]
        if not exact_match.empty:
            # Interpolate directly for the given age
            age *= 1e9  # Convert age from Gyr to years for interpolation
            if age < min(exact_match['star_age']) or age > max(exact_match['star_age']):
                raise ValueError("Age is out of bounds for the given mass and Z.")
            Teff = 10 ** np.interp(age, exact_match['star_age'], exact_match['log_Teff'])
            logg = np.interp(age, exact_match['star_age'], exact_match['log_g'])
            fcz = np.interp(age, exact_match['star_age'], exact_match['log_f_cz'])
            return Teff, logg, fcz

    # Extract unique logZ values from the data
    unique_logZ = data['logZ'].unique()
    if logZ > max(unique_logZ) or logZ < min(unique_logZ):
        raise ValueError(f"log(Z) value {logZ} is out of bounds. Valid range: {min(unique_logZ)} to {max(unique_logZ)}")

    # Find the two logZ values that bracket the input logZ
    logZ1 = max(unique_logZ[unique_logZ <= logZ])
    logZ2 = min(unique_logZ[unique_logZ >= logZ])

    # Extract unique mass values
    unique_masses = data['star_mass'].unique()
    if mass > max(unique_masses) or mass < min(unique_masses):
        raise ValueError(f"Mass value {mass} is out of bounds. Valid range: {min(unique_masses)} to {max(unique_masses)}")

    # Find the two mass values that bracket the input mass
    mass1 = max(unique_masses[unique_masses <= mass])
    mass2 = min(unique_masses[unique_masses > mass])

    # Filter data for the bracketing logZ and mass values
    filtered_data = data[(data['logZ'].between(logZ1, logZ2)) & (data['star_mass'].between(mass1, mass2))]

    if filtered_data.empty:
        raise ValueError("No data available for the given logZ and mass range.")

    # Interpolate for the given age within the filtered data
    age *= 1e9  # Convert age from Gyr to years for interpolation
    interpolated_points = []
    for (logZ_val, mass_val), group in filtered_data.groupby(['logZ', 'star_mass']):
        if age < min(group['star_age']) or age > max(group['star_age']):
            continue
        # Interpolate Teff, logg, and fcz for the given age
        log_Teff = np.interp(age, group['star_age'], group['log_Teff'])
        logg = np.interp(age, group['star_age'], group['log_g'])
        log_f_cz = np.interp(age, group['star_age'], group['log_f_cz'])
        interpolated_points.append((logZ_val, mass_val, log_Teff, logg, log_f_cz))

    if not interpolated_points:
        raise ValueError("No valid age range found for interpolation.")

    # Perform 2D interpolation over logZ and mass for the final values
    logZ_vals, mass_vals, log_Teff_vals, logg_vals, log_f_cz_vals = zip(*interpolated_points)
    final_log_Teff = griddata((logZ_vals, mass_vals), log_Teff_vals, (logZ, mass), method='linear')
    final_logg = griddata((logZ_vals, mass_vals), logg_vals, (logZ, mass), method='linear')
    final_log_f_cz = griddata((logZ_vals, mass_vals), log_f_cz_vals, (logZ, mass), method='linear')

    if np.any(np.isnan([final_log_Teff, final_logg, final_log_f_cz])):
        raise ValueError("Interpolation failed. Check input parameters and data consistency.")

    # Convert log_Teff back to Teff
    final_Teff = 10 ** final_log_Teff
    final_f_cz = 10 ** final_log_f_cz  # Convert log(fcz) back to fcz

    return final_Teff, final_logg, final_f_cz

def interpolate_by_mass_age_FeH(mass, age, FeH, data):
    '''
    Interpolates the convection zone value for the given input parameters.
    Parameters:
    mass (float): Stellar mass in solar masses.
    age (float): Stellar age in Gyr.
    FeH (float): Stellar metallicity ([Fe/H]).
    data (DataFrame): DataFrame containing the grid points and convection zone values.
    Returns:
    tuple: A tuple containing the interpolated convection zone value and other parameters (Teff, logg, fcz).
    '''
    # Convert [Fe/H] to Z for interpolation
    Z_sun = 0.0142  # Solar metallicity
    Z = Z_sun * 10 ** FeH
    return interpolate_by_mass_age_Z(mass, age, Z, data)

def interpolate_by_Teff_logg_Z(Teff, logg, Z, data):
    '''
    Interpolates the convection zone value for the given input parameters.
    Parameters:
    Teff (float): Effective temperature in K.
    logg (float): Surface gravity in cm/s^2.
    Z (float): Stellar metallicity (Z).
    data (DataFrame): DataFrame containing the grid points and convection zone values.
    Returns:
    tuple: A tuple containing the interpolated convection zone value and other parameters (best_mass, age_in_Gyr, fcz).
    '''
    # Convert Z to log scale for interpolation
    data['logZ'] = np.log10(data['Z'])
    logZ = np.log10(Z)

    # Extract unique logZ values from the data
    unique_logZ = np.sort(data['logZ'].unique())

    # Check if Z is within bounds
    if logZ < min(unique_logZ) or logZ > max(unique_logZ):
        print(f"Warning: log(Z) value {logZ} is out of bounds. Valid range: {min(unique_logZ)} to {max(unique_logZ)}")
        return np.nan, np.nan, np.nan

    # Check if logZ is exactly on a grid point
    if logZ in unique_logZ:
        filtered_data = data[data['logZ'] == logZ]
    else:
        # Find the two closest logZ values for interpolation
        lower_logZ = max(unique_logZ[unique_logZ < logZ])
        upper_logZ = min(unique_logZ[unique_logZ > logZ])

        # Filter data for the two closest logZ values
        lower_data = data[data['logZ'] == lower_logZ]
        upper_data = data[data['logZ'] == upper_logZ]

        # Combine the two datasets for interpolation
        filtered_data = pd.concat([lower_data, upper_data])

    # Check if Teff and logg are within bounds for the filtered data
    if Teff < min(10 ** filtered_data['log_Teff']) or Teff > max(10 ** filtered_data['log_Teff']):
        print(f"Warning: Teff = {Teff} is out of bounds for Z = {Z}.")
        return np.nan, np.nan, np.nan

    if logg < min(filtered_data['log_g']) or logg > max(filtered_data['log_g']):
        print(f"Warning: logg = {logg} is out of bounds for Z = {Z}.")
        return np.nan, np.nan, np.nan

    # Interpolate over Teff and logg for the given Z
    interpolated_points = []
    for mass, group in filtered_data.groupby('star_mass'):
        # Check if Teff and logg are within bounds for this mass
        if Teff < min(10 ** group['log_Teff']) or Teff > max(10 ** group['log_Teff']):
            continue
        if logg < min(group['log_g']) or logg > max(group['log_g']):
            continue

        # Interpolate fcz and age for the given Teff and logg
        fcz = griddata(
            (10 ** group['log_Teff'], group['log_g']),
            group['log_f_cz'],
            (Teff, logg),
            method='linear'
        )

        age = griddata(
            (10 ** group['log_Teff'], group['log_g']),
            group['star_age'],
            (Teff, logg),
            method='linear'
        )

        if np.isnan(fcz) or np.isnan(age):
            continue

        interpolated_points.append((mass, age, fcz))

    if not interpolated_points:
        print(f"Warning: No valid interpolation points found for Teff = {Teff}, logg = {logg}, Z = {Z}.")
        return np.nan, np.nan, np.nan

    # Perform 1D interpolation over mass for the final fcz, age, and best mass values
    masses, ages, fcz_values = zip(*interpolated_points)
    best_mass = masses[np.argmin(np.abs(fcz_values - np.mean(fcz_values)))]
    final_log_fcz = np.interp(best_mass, masses, fcz_values)
    final_fcz = 10 ** final_log_fcz  # Convert log(fcz) back to fcz
    final_age = np.interp(best_mass, masses, ages) / 1e9  # Convert age to Gyr

    if np.isnan(final_fcz) or np.isnan(final_age) or np.isnan(best_mass):
        print(f"Warning: Interpolation failed for Teff = {Teff}, logg = {logg}, Z = {Z}.")
        return np.nan, np.nan, np.nan

    return best_mass, final_age, final_fcz

def interpolate_by_Teff_logg_FeH(Teff, logg, FeH, data):
    '''
    Interpolates the convection zone value for the given input parameters.
    Parameters:
    Teff (float): Effective temperature in K.
    logg (float): Surface gravity in cm/s^2.
    FeH (float): Stellar metallicity ([Fe/H]).
    data (DataFrame): DataFrame containing the grid points and convection zone values.
    Returns:
    tuple: A tuple containing the interpolated convection zone value and other parameters (best_mass, age_in_Gyr, fcz).
    '''
    # Convert [Fe/H] to Z for interpolation
    Z_sun = 0.0142  # Solar metallicity
    Z = Z_sun * 10 ** FeH
    return interpolate_by_Teff_logg_Z(Teff, logg, Z, data)

def interpolate_f_cz(input = 'MaZ', *args):
    '''
    A wrapper function to perform interpolation based on the specified input and output parameters.
    Parameters:
    input (str): The type of input parameters
    - 'MaZ': Interpolation based on mass, age, and metallicity (Z) to get Teff, logg, and fcz.
    - 'tgZ': Interpolation based on Teff, logg, and metallicity (Z) to get mass, age, and fcz.
    - 'Mam': Interpolation based on mass, age, and [Fe/H] to get Teff, logg, and fcz.
    - 'tgm': Interpolation based on Teff, logg, and [Fe/H] to get mass, age, and fcz.
    *args: The input parameters for interpolation.
    Returns:
    tuple: A tuple containing the interpolated values based on the input parameters.
    '''
    data = read_convection_zone_data('./week10/dat/convection_zone_grid.csv')
    
    if data is None:
        raise ValueError("Data could not be loaded. Please check the file path and format.")

    if input == 'MaZ':
        if len(args) != 3:
            raise ValueError("For input 'MaZ', please provide mass, age, and Z.")
        return interpolate_by_mass_age_Z(*args, data)

    elif input == 'tgZ':
        if len(args) != 3:
            raise ValueError("For input 'tgZ', please provide Teff, logg, and Z.")
        return interpolate_by_Teff_logg_Z(*args, data)

    elif input == 'Mam':
        if len(args) != 3:
            raise ValueError("For input 'Mam', please provide mass, age, and [Fe/H].")
        return interpolate_by_mass_age_FeH(*args, data)

    elif input == 'tgm':
        if len(args) != 3:
            raise ValueError("For input 'tgm', please provide Teff, logg, and [Fe/H].")
        return interpolate_by_Teff_logg_FeH(*args, data)

    else:
        raise ValueError("Invalid input or output type.")

if __name__ == "__main__":
    # print(interpolate_f_cz('MaZ', 1.141, 0.865, 0.014 * 10 **(0.132)))
    # print(interpolate_f_cz('tgZ', 6029, 4.57, 0.014 * 10 **(0.132)))
    # Read the convection zone data from the CSV file
    data = read_convection_zone_data('./week10/dat/convection_zone_grid.csv')
    
    # if data is not None:
    #     # Define input parameters for interpolation
    #     mass = 1.00  # Solar masses
    #     age = 4.61   # Gyr
    #     Z = 0.0142    # Metallicity

    #     try:
    #         # Perform interpolation to get convection zone values
    #         Teff, logg, fcz = interpolate_by_mass_age_Z(mass, age, Z, data)
    #         print(f"Interpolated values for Mass: {mass} M_sun, Age: {age} Gyr, Z: {Z}:")
    #         print(f"Effective Temperature (Teff): {Teff:.2f} K")
    #         print(f"Surface Gravity (logg): {logg:.2f} cm/s^2")
    #         print(f"Convection Zone Fraction (fcz): {fcz:.4f}")
    #     except ValueError as e:
    #         print(e)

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