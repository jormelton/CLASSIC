#!/usr/bin/env python3
"""
NetCDF Meteorology Data Quality Check Script

Checks meteorological variables in NetCDF files for values outside reasonable limits.
Processes files efficiently in chunks to handle large datasets.


Use:

# Check a single file
python checkMetQC.py tmp_crujra_v3.5d_1deg_1901_2024.nc

# Check multiple files with custom chunk size and output log
python checkMetQC.py *.nc --chunk-size 500 --output quality_report.txt

# Use custom limits
python checkMetQC.py *.nc --limits custom_limits.json --output report.txt

"""

import xarray as xr
import numpy as np
import os
import sys
from datetime import datetime
import argparse

# Define reasonable limits for each meteorological variable
VARIABLE_LIMITS = {
    'tmp': (-80, 80),           # Temperature in Celsius so > 80 or < -80 is unreasonable.
    'pre': (0, 100),           # Precipitation in mm/s. World record is apparently 38mm in 1 min.
    'pres': (8.3E4, 1.14E5),        # Pressure in Pa
    'spfh': (0, 0.2),           # Specific humidity in kg/kg
    'tswrf': (0, 1361.),         # Shortwave radiation in in W/m2 so > the solar constant or < 0 is unreasonable.
    'wind': (0, 100),           # Wind speed in m/s. World record is apparently 407 km/h so about 111 m/s
    'fd': (0, 1),              # Fraction diffuse radiation, so < 0 or > 1 is unreasonable
    'dlwrf': (0, 1361.),         # Downward longwave radiation in W/m2 so > the solar constant or < 0 is unreasonable.
}

def get_variable_from_filename(filename):
    """
    Extract variable name from filename using more robust matching.
    Sorts variables by length (longest first) to avoid substring conflicts.
    """
    basename = os.path.basename(filename)
    
    # Sort variables by length (longest first) to avoid substring matching issues
    # This ensures 'pres' is checked before 'pre'
    sorted_vars = sorted(VARIABLE_LIMITS.keys(), key=len, reverse=True)
    
    for var in sorted_vars:
        # Check for exact matches with common delimiters
        if (basename.startswith(var + '_') or 
            basename.startswith(var + '.') or 
            basename.startswith(var + '-') or
            basename == var):
            return var
        
        # Check if it starts with variable and next character is not alphanumeric
        if basename.startswith(var) and len(basename) > len(var):
            next_char = basename[len(var)]
            if not next_char.isalnum():
                return var
    
    return None

def check_netcdf_quality(filepath, chunk_size=1000, output_file=None):
    """
    Check NetCDF file for values outside reasonable limits.
    Modified to work without Dask chunking and better error handling.
    """
    
    # Determine variable from filename
    variable = get_variable_from_filename(filepath)
    if variable is None:
        print(f"ERROR: Could not determine variable type from filename: {filepath}")
        print(f"       Expected filename to start with one of: {list(VARIABLE_LIMITS.keys())}")
        print(f"       Filename: {os.path.basename(filepath)}")
        return None  # Return None to indicate failure
    
    if variable not in VARIABLE_LIMITS:
        print(f"ERROR: No limits defined for variable '{variable}' in file: {filepath}")
        print(f"       Available variables: {list(VARIABLE_LIMITS.keys())}")
        return None  # Return None to indicate failure
    
    min_val, max_val = VARIABLE_LIMITS[variable]
    
    print(f"\nProcessing {filepath}")
    print(f"Variable: {variable}, Limits: [{min_val}, {max_val}]")
    
    # Rest of the function remains the same...
    # Open dataset WITHOUT chunking
    try:
        ds = xr.open_dataset(filepath)
    except Exception as e:
        print(f"ERROR: Cannot open file {filepath}: {e}")
        return None
    
    # Get the main variable
    if variable in ds.variables:
        data_var = ds[variable]
    else:
        # Try to find the main data variable
        data_vars = [var for var in ds.data_vars if var not in ['time', 'lat', 'lon']]
        if len(data_vars) == 1:
            data_var = ds[data_vars[0]]
            print(f"Using data variable: {data_vars[0]}")
        else:
            print(f"ERROR: Could not identify main data variable in {filepath}")
            print(f"       Available data variables: {list(ds.data_vars)}")
            ds.close()
            return None
    
    # ... rest of the function remains the same until the end
    
    # Get metadata
    fill_value = getattr(data_var, '_FillValue', None)
    missing_value = getattr(data_var, 'missing_value', None)
    
    total_issues = 0
    total_points = 0
    issues_log = []
    
    # Get coordinate arrays
    times = ds.time.values
    lats = ds.lat.values
    lons = ds.lon.values
    n_times = len(times)
    
    print(f"Dataset shape: {data_var.shape}")
    print(f"Processing {n_times} time steps in chunks of {chunk_size}")
    
    # Process in time chunks to manage memory
    for start_idx in range(0, n_times, chunk_size):
        end_idx = min(start_idx + chunk_size, n_times)
        print(f"Processing time steps {start_idx} to {end_idx-1} of {n_times}")
        
        try:
            # Load only the time slice we need
            chunk = data_var.isel(time=slice(start_idx, end_idx)).values
            
            # Create mask for valid data
            valid_mask = np.ones(chunk.shape, dtype=bool)
            
            if fill_value is not None:
                valid_mask &= (chunk != fill_value)
            if missing_value is not None:
                valid_mask &= (chunk != missing_value)
            
            # Check for NaN values
            valid_mask &= ~np.isnan(chunk)
            
            # Check for values outside limits
            outside_limits = valid_mask & ((chunk < min_val) | (chunk > max_val))
            
            # Count issues
            n_issues = np.sum(outside_limits)
            n_valid = np.sum(valid_mask)
            
            total_issues += n_issues
            total_points += n_valid
            
            if n_issues > 0:
                # Find locations of issues
                time_indices, lat_indices, lon_indices = np.where(outside_limits)
                
                for i in range(len(time_indices)):
                    t_idx = time_indices[i] + start_idx
                    lat_idx = lat_indices[i]
                    lon_idx = lon_indices[i]
                    
                    value = chunk[time_indices[i], lat_indices[i], lon_indices[i]]
                    time_val = times[t_idx]
                    lat_val = lats[lat_idx]
                    lon_val = lons[lon_idx]
                    
                    issue_str = (f"Time: {time_val}, Lat: {lat_val:.2f}, "
                               f"Lon: {lon_val:.2f}, Value: {value:.6f}")
                    
                    issues_log.append(issue_str)
                    
                    if len(issues_log) <= 10:
                        print(f"  Issue: {issue_str}")
                    elif len(issues_log) == 11:
                        print("  ... (additional issues will be logged to file)")
            
            # Clean up chunk from memory
            del chunk
            
        except MemoryError:
            print(f"ERROR: Memory error at chunk {start_idx}-{end_idx}. Try reducing chunk_size.")
            break
        except Exception as e:
            print(f"ERROR: Error processing chunk {start_idx}-{end_idx}: {e}")
            continue
    
    # Summary and cleanup
    print(f"\nSummary for {filepath}:")
    print(f"Total valid data points: {total_points:,}")
    print(f"Total issues found: {total_issues:,}")
    if total_points > 0:
        print(f"Percentage with issues: {(total_issues/total_points)*100:.4f}%")
    
    # Write detailed log if requested
    if output_file and issues_log:
        with open(output_file, 'a') as f:
            f.write(f"\n{'='*60}\n")
            f.write(f"File: {filepath}\n")
            f.write(f"Variable: {variable}, Limits: [{min_val}, {max_val}]\n")
            f.write(f"Total issues: {total_issues}\n")
            f.write(f"Issues found:\n")
            for issue in issues_log:
                f.write(f"  {issue}\n")
    
    ds.close()
    return total_issues

def main():
    parser = argparse.ArgumentParser(description='Check NetCDF meteorology files for data quality issues')
    parser.add_argument('files', nargs='+', help='NetCDF files to check')
    parser.add_argument('--chunk-size', type=int, default=1000, 
                       help='Number of time steps to process at once (default: 1000)')
    parser.add_argument('--output', '-o', type=str, 
                       help='Output file for detailed issue log')
    parser.add_argument('--limits', type=str, 
                       help='JSON file with custom variable limits')
    
    args = parser.parse_args()
    
    # Load custom limits if provided
    if args.limits:
        import json
        try:
            with open(args.limits, 'r') as f:
                custom_limits = json.load(f)
            VARIABLE_LIMITS.update(custom_limits)
            print(f"Loaded custom limits from {args.limits}")
        except Exception as e:
            print(f"ERROR: Error loading custom limits: {e}")
            return 1
    
    # Initialize output file
    if args.output:
        with open(args.output, 'w') as f:
            f.write(f"NetCDF Quality Check Report\n")
            f.write(f"Generated: {datetime.now()}\n")
            f.write(f"Variable limits used: {VARIABLE_LIMITS}\n")
    
    # Track results
    total_files_processed = 0
    total_files_with_issues = 0
    files_with_errors = []
    files_not_found = []
    
    # Process each file
    for filepath in args.files:
        if not os.path.exists(filepath):
            print(f"ERROR: File not found: {filepath}")
            files_not_found.append(filepath)
            continue
        
        try:
            issues = check_netcdf_quality(filepath, args.chunk_size, args.output)
            
            if issues is None:
                # Function returned None indicating an error (couldn't identify variable, etc.)
                files_with_errors.append(filepath)
                print(f"SKIPPING: {filepath} due to errors above")
            else:
                total_files_processed += 1
                if issues > 0:
                    total_files_with_issues += 1
                    
        except Exception as e:
            print(f"ERROR: Unexpected error processing {filepath}: {e}")
            files_with_errors.append(filepath)
    
    # Final summary
    print(f"\n{'='*60}")
    print(f"FINAL SUMMARY:")
    print(f"Files requested: {len(args.files)}")
    print(f"Files not found: {len(files_not_found)}")
    print(f"Files with errors (skipped): {len(files_with_errors)}")
    print(f"Files successfully processed: {total_files_processed}")
    print(f"Files with data quality issues: {total_files_with_issues}")
    
    if files_not_found:
        print(f"\nFiles not found:")
        for f in files_not_found:
            print(f"  - {f}")
    
    if files_with_errors:
        print(f"\nFiles with errors (variable identification, etc.):")
        for f in files_with_errors:
            print(f"  - {f}")
    
    if args.output:
        print(f"\nDetailed log written to: {args.output}")
        
        # Also log errors to output file
        if files_with_errors or files_not_found:
            with open(args.output, 'a') as f:
                f.write(f"\n{'='*60}\n")
                f.write(f"PROCESSING ERRORS:\n")
                if files_not_found:
                    f.write(f"Files not found:\n")
                    for filepath in files_not_found:
                        f.write(f"  - {filepath}\n")
                if files_with_errors:
                    f.write(f"Files with errors:\n")
                    for filepath in files_with_errors:
                        f.write(f"  - {filepath}\n")
    
    # Return appropriate exit code
    if files_with_errors or files_not_found:
        return 1  # Some files had errors
    else:
        return 0  # All files processed successfully

if __name__ == "__main__":
    sys.exit(main())
