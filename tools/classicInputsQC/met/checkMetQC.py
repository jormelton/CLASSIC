#!/usr/bin/env python3
"""
NetCDF Meteorology Data Quality Check Script - Fast Local Copy with Dask Threads

Checks meteorological variables in NetCDF files for values outside reasonable limits.
Uses local scratch space ($TMPDIR) and optional Dask arrays with threads scheduler.

If you are NOT on an HPC, use the options: --no-local-copy --chunk-size 1000 (or some suitably small number)
"""

import xarray as xr
import numpy as np
import os
import sys
import shutil
from datetime import datetime
import argparse
import json
import warnings
warnings.filterwarnings('ignore')

# Try to import Dask
try:
    import dask
    DASK_AVAILABLE = True
    # Configure Dask to use threads only
    dask.config.set({
        'scheduler': 'threads',
        'array.chunk-size': '2GB',
        'temporary-directory': os.environ.get('TMPDIR', '/tmp'),
    })
except ImportError:
    DASK_AVAILABLE = False

# Define reasonable limits for each meteorological variable
VARIABLE_LIMITS = {
    'tmp': (-80, 80),           # Temperature in Celsius
    'pre': (0, 100),           # Precipitation in mm/s
    'pres': (8.3E4, 1.14E5),   # Pressure in Pa
    'spfh': (1E-6, 0.2),          # Specific humidity in kg/kg
    'tswrf': (0, 1361.),       # Shortwave radiation in W/m2
    'wind': (0, 100),          # Wind speed in m/s
    'fd': (0, 1),              # Fraction diffuse radiation
    'dlwrf': (0, 1361.),       # Downward longwave radiation in W/m2
}

def get_local_scratch_dir():
    """Get the best local scratch directory for the HPC system."""
    if 'TMPDIR' in os.environ and os.path.exists(os.environ['TMPDIR']):
        tmpdir = os.environ['TMPDIR']
        if os.access(tmpdir, os.W_OK):
            return tmpdir
    
    for test_dir in ['/dev/shm', '/tmp', '/var/tmp']:
        if os.path.exists(test_dir) and os.access(test_dir, os.W_OK):
            return test_dir
    
    return None

def get_file_size_mb(filepath):
    """Get file size in MB."""
    return os.path.getsize(filepath) / (1024 * 1024)

def check_scratch_space(scratch_dir, required_mb):
    """Check if scratch directory has enough space."""
    try:
        statvfs = os.statvfs(scratch_dir)
        free_mb = (statvfs.f_bavail * statvfs.f_frsize) / (1024 * 1024)
        return free_mb >= required_mb
    except:
        return True

def get_variable_from_filename(filename, variable_mapping=None):
    """Extract variable name from filename using robust matching."""
    basename = os.path.basename(filename)
    
    if not variable_mapping:
        sorted_vars = sorted(VARIABLE_LIMITS.keys(), key=len, reverse=True)
        
        for var in sorted_vars:
            if (basename.startswith(var + '_') or 
                basename.startswith(var + '.') or 
                basename.startswith(var + '-') or
                basename == var):
                return var
            
            if basename.startswith(var) and len(basename) > len(var):
                next_char = basename[len(var)]
                if not next_char.isalnum():
                    return var
        
        return None
    
    sorted_folder_vars = sorted(variable_mapping.keys(), key=len, reverse=True)
    
    for folder_var in sorted_folder_vars:
        if (basename.startswith(folder_var + '_') or 
            basename.startswith(folder_var + '.') or 
            basename.startswith(folder_var + '-') or
            basename == folder_var):
            mapped_var = variable_mapping[folder_var]
            if mapped_var in VARIABLE_LIMITS:
                return mapped_var
        
        if basename.startswith(folder_var) and len(basename) > len(folder_var):
            next_char = basename[len(folder_var)]
            if not next_char.isalnum():
                mapped_var = variable_mapping[folder_var]
                if mapped_var in VARIABLE_LIMITS:
                    return mapped_var
    
    return get_variable_from_filename(filename, None)

def check_netcdf_quality_optimized_with_filename(filepath, original_filepath=None, chunk_size=15000, 
                                               output_file=None, variable_mapping=None, use_dask=False):
    """
    Quality check with option to use different filepath for variable detection.
    This is needed when processing from local scratch with renamed files.
    """
    
    # Use original filepath for variable detection if provided
    filename_for_detection = original_filepath if original_filepath else filepath
    
    # Determine variable from filename
    variable = get_variable_from_filename(filename_for_detection, variable_mapping)
    if variable is None:
        print(f"ERROR: Could not determine variable type from filename: {filename_for_detection}")
        return None
    
    if variable not in VARIABLE_LIMITS:
        print(f"ERROR: No limits defined for variable '{variable}' in file: {filepath}")
        return None
    
    min_val, max_val = VARIABLE_LIMITS[variable]
    
    print(f"Variable: {variable}, Limits: [{min_val}, {max_val}]")
    
    # Open dataset - with or without Dask chunking
    try:
        if use_dask and DASK_AVAILABLE:
            print(f"Opening with Dask chunks: {chunk_size} time steps")
            ds = xr.open_dataset(filepath, chunks={'time': chunk_size, 'lat': -1, 'lon': -1})
            processing_method = "Dask arrays (threads)"
        else:
            ds = xr.open_dataset(filepath)
            processing_method = "Pure numpy"
            
        print(f"Processing method: {processing_method}")
            
    except Exception as e:
        print(f"ERROR: Cannot open file {filepath}: {e}")
        return None
    
    # Get the main variable
    if variable in ds.variables:
        data_var = ds[variable]
    else:
        data_vars = [var for var in ds.data_vars if var not in ['time', 'lat', 'lon']]
        if len(data_vars) == 1:
            data_var = ds[data_vars[0]]
            print(f"Using data variable: {data_vars[0]}")
        else:
            print(f"ERROR: Could not identify main data variable")
            ds.close()
            return None
    
    print(f"Dataset shape: {data_var.shape}")
    if hasattr(data_var, 'chunks') and data_var.chunks:
        print(f"Dask chunks: {[len(c) for c in data_var.chunks]}")
    
    # Get metadata
    fill_value = getattr(data_var, '_FillValue', None)
    missing_value = getattr(data_var, 'missing_value', None)
    
    try:
        if use_dask and DASK_AVAILABLE and hasattr(data_var, 'chunks') and data_var.chunks:
            # Use Dask processing
            print("Processing with Dask arrays...")
            
            # Create masks using Dask operations
            valid_mask = ~data_var.isnull()
            
            if fill_value is not None:
                valid_mask = valid_mask & (data_var != fill_value)
            if missing_value is not None:
                valid_mask = valid_mask & (data_var != missing_value)
            
            # Check limits
            outside_limits = valid_mask & ((data_var < min_val) | (data_var > max_val))
            
            # Compute with threads scheduler
            with dask.config.set(scheduler='threads'):
                total_points = valid_mask.sum().compute()
                total_issues = outside_limits.sum().compute()
            
            total_points = int(total_points)
            total_issues = int(total_issues)
            
        else:
            # Use numpy chunked processing
            print("Processing with numpy chunks...")
            n_times = data_var.shape[0]
            total_issues = 0
            total_points = 0
            
            for start_idx in range(0, n_times, chunk_size):
                end_idx = min(start_idx + chunk_size, n_times)
                
                # Load chunk
                chunk = data_var.isel(time=slice(start_idx, end_idx)).values
                
                # Create validity mask
                valid_mask = np.isfinite(chunk)
                
                if fill_value is not None:
                    valid_mask &= (chunk != fill_value)
                if missing_value is not None:
                    valid_mask &= (chunk != missing_value)
                
                # Check limits
                outside_limits = valid_mask & ((chunk < min_val) | (chunk > max_val))
                
                # Count
                chunk_issues = np.count_nonzero(outside_limits)
                chunk_points = np.count_nonzero(valid_mask)
                
                total_issues += chunk_issues
                total_points += chunk_points
                
                # Progress reporting
                if start_idx % (chunk_size * 20) == 0:
                    progress = (end_idx / n_times) * 100
                    print(f"  Progress: {progress:.1f}% - Issues so far: {total_issues:,}")
                
                # Clean up
                del chunk, valid_mask, outside_limits
        
    except Exception as e:
        print(f"ERROR during processing: {e}")
        ds.close()
        return None
    
    # Summary
    print(f"Total valid data points: {total_points:,}")
    print(f"Total issues found: {total_issues:,}")
    if total_points > 0:
        print(f"Percentage with issues: {(total_issues/total_points)*100:.6f}%")
    
    # Write to output file - use original filepath for logging
    if output_file:
        log_filepath = original_filepath if original_filepath else filepath
        with open(output_file, 'a') as f:
            f.write(f"\n{'='*60}\n")
            f.write(f"File: {log_filepath}\n")
            f.write(f"Variable: {variable}, Limits: [{min_val}, {max_val}]\n")
            f.write(f"Dataset shape: {data_var.shape}\n")
            f.write(f"Processing method: {processing_method}\n")
            f.write(f"Total valid points: {total_points:,}\n")
            f.write(f"Total issues: {total_issues:,}\n")
            if total_points > 0:
                f.write(f"Percentage with issues: {(total_issues/total_points)*100:.6f}%\n")
    
    ds.close()
    return total_issues

def check_netcdf_quality_optimized(filepath, chunk_size=15000, output_file=None, 
                                  variable_mapping=None, use_dask=False):
    """
    Quality check with option for Dask arrays (threads only) or pure numpy.
    """
    return check_netcdf_quality_optimized_with_filename(
        filepath, None, chunk_size, output_file, variable_mapping, use_dask
    )

def process_with_local_copy(filepath, chunk_size=15000, output_file=None, 
                          variable_mapping=None, scratch_dir=None, 
                          force_copy=False, size_threshold_mb=100, use_dask=False):
    """
    Copy file to local scratch space first, then process.
    """
    
    original_filename = os.path.basename(filepath)
    file_size_mb = get_file_size_mb(filepath)
    
    print(f"\nProcessing {original_filename} ({file_size_mb:.1f} MB)")
    
    # Determine if we should use local copy
    if scratch_dir is None:
        scratch_dir = get_local_scratch_dir()
    
    use_local_copy = (
        scratch_dir is not None and 
        (force_copy or file_size_mb >= size_threshold_mb) and
        check_scratch_space(scratch_dir, file_size_mb * 1.1)
    )
    
    if not use_local_copy:
        if scratch_dir is None:
            print("  No suitable scratch space found, processing from original location")
        elif file_size_mb < size_threshold_mb:
            print(f"  File too small ({file_size_mb:.1f} MB < {size_threshold_mb} MB), processing from original")
        else:
            print("  Insufficient scratch space, processing from original")
        
        return check_netcdf_quality_optimized(filepath, chunk_size, output_file, variable_mapping, use_dask)
    
    # Copy to local scratch and process
    local_filepath = None
    try:
        print(f"  Copying to scratch space: {scratch_dir}")
        
        local_filepath = os.path.join(scratch_dir, f"qc_temp_{os.getpid()}_{original_filename}")
        
        copy_start = datetime.now()
        shutil.copy2(filepath, local_filepath)
        copy_time = (datetime.now() - copy_start).total_seconds()
        
        copy_speed_mb_s = file_size_mb / copy_time if copy_time > 0 else 0
        print(f"  Copy completed in {copy_time:.1f}s ({copy_speed_mb_s:.1f} MB/s)")
        
        # Process from local copy BUT use original filepath for variable detection
        process_start = datetime.now()
        result = check_netcdf_quality_optimized_with_filename(
            local_filepath, 
            original_filepath=filepath,  # Pass original for variable detection
            chunk_size=chunk_size, 
            output_file=output_file, 
            variable_mapping=variable_mapping, 
            use_dask=use_dask
        )
        process_time = (datetime.now() - process_start).total_seconds()
        
        print(f"  Processing completed in {process_time:.1f}s")
        print(f"  Total time: {copy_time + process_time:.1f}s")
        
        return result
        
    except Exception as e:
        print(f"  ERROR with local copy: {e}")
        print(f"  Falling back to original location")
        return check_netcdf_quality_optimized(filepath, chunk_size, output_file, variable_mapping, use_dask)
        
    finally:
        if local_filepath and os.path.exists(local_filepath):
            try:
                os.remove(local_filepath)
                print(f"  Cleaned up local copy")
            except Exception as e:
                print(f"  WARNING: Could not clean up {local_filepath}: {e}")

def load_variable_mapping(mapping_input):
    """Load variable mapping from either a JSON file or a JSON string."""
    if mapping_input.startswith('{'):
        try:
            return json.loads(mapping_input)
        except json.JSONDecodeError as e:
            raise ValueError(f"Invalid JSON string: {e}")
    else:
        try:
            with open(mapping_input, 'r') as f:
                return json.load(f)
        except FileNotFoundError:
            raise FileNotFoundError(f"Variable mapping file not found: {mapping_input}")
        except json.JSONDecodeError as e:
            raise ValueError(f"Invalid JSON in mapping file {mapping_input}: {e}")

def main():
    parser = argparse.ArgumentParser(description='Fast NetCDF quality checker with local copy and optional Dask threads')
    parser.add_argument('files', nargs='+', help='NetCDF files to check')
    parser.add_argument('--chunk-size', type=int, default=15000,
                       help='Time steps per chunk (default: 15000)')
    parser.add_argument('--output', '-o', type=str,
                       help='Output file for detailed issue log')
    parser.add_argument('--limits', type=str,
                       help='JSON file with custom variable limits')
    parser.add_argument('--var-mapping', '--variable-mapping', type=str,
                       help='Variable name mapping as JSON file or JSON string')
    parser.add_argument('--scratch-dir', type=str,
                       help='Override scratch directory (default: auto-detect $TMPDIR)')
    parser.add_argument('--no-local-copy', action='store_true',
                       help='Disable local copy optimization')
    parser.add_argument('--force-copy', action='store_true',
                       help='Always copy files regardless of size')
    parser.add_argument('--size-threshold', type=float, default=100,
                       help='Only copy files larger than this many MB (default: 100)')
    parser.add_argument('--large-chunks', action='store_true',
                       help='Use very large chunks (30000) for maximum speed')
    parser.add_argument('--use-dask', action='store_true',
                       help='Use Dask arrays with threads scheduler')
    
    args = parser.parse_args()
    
    # Adjust chunk size
    if args.large_chunks:
        args.chunk_size = 30000
        print(f"Using large chunks: {args.chunk_size} time steps per chunk")
    
    # Check Dask availability
    if args.use_dask and not DASK_AVAILABLE:
        print("WARNING: Dask not available, falling back to pure numpy")
        print("Install with: pip install dask")
        args.use_dask = False
    
    # Load custom limits and variable mapping
    if args.limits:
        try:
            with open(args.limits, 'r') as f:
                custom_limits = json.load(f)
            VARIABLE_LIMITS.update(custom_limits)
            print(f"Loaded custom limits from {args.limits}")
        except Exception as e:
            print(f"ERROR: Error loading custom limits: {e}")
            return 1
    
    variable_mapping = None
    if args.var_mapping:
        try:
            variable_mapping = load_variable_mapping(args.var_mapping)
            print(f"Loaded variable mapping: {variable_mapping}")
        except Exception as e:
            print(f"ERROR: Error loading variable mapping: {e}")
            return 1
    
    # Check scratch space
    scratch_dir = args.scratch_dir
    if not args.no_local_copy:
        if scratch_dir is None:
            scratch_dir = get_local_scratch_dir()
        
        if scratch_dir:
            print(f"Using scratch directory: {scratch_dir}")
            try:
                statvfs = os.statvfs(scratch_dir)
                free_gb = (statvfs.f_bavail * statvfs.f_frsize) / (1024**3)
                print(f"Available scratch space: {free_gb:.1f} GB")
            except:
                print("Could not determine available scratch space")
        else:
            print("No suitable scratch directory found")
    
    # Initialize output file
    if args.output:
        with open(args.output, 'w') as f:
            f.write(f"NetCDF Quality Check Report (Fast Version)\n")
            f.write(f"Generated: {datetime.now()}\n")
            f.write(f"Processing: {'Dask arrays (threads)' if args.use_dask else 'Pure numpy'} + Local copy\n")
            f.write(f"Chunk size: {args.chunk_size} time steps\n")
            f.write(f"Variable limits used: {VARIABLE_LIMITS}\n")
            if variable_mapping:
                f.write(f"Variable mapping used: {variable_mapping}\n")
    
    # Process files
    total_files_processed = 0
    total_files_with_issues = 0
    files_with_errors = []
    files_not_found = []
    
    processing_method = f"{'Dask threads + ' if args.use_dask else ''}Local copy optimization"
    print(f"\nProcessing {len(args.files)} files using {processing_method}")
    
    start_time = datetime.now()
    
    for i, filepath in enumerate(args.files):
        print(f"\n[{i+1}/{len(args.files)}] {os.path.basename(filepath)}")
        
        if not os.path.exists(filepath):
            print(f"ERROR: File not found: {filepath}")
            files_not_found.append(filepath)
            continue
        
        try:
            if args.no_local_copy:
                issues = check_netcdf_quality_optimized(filepath, args.chunk_size, args.output, variable_mapping, args.use_dask)
            else:
                issues = process_with_local_copy(
                    filepath,
                    chunk_size=args.chunk_size,
                    output_file=args.output,
                    variable_mapping=variable_mapping,
                    scratch_dir=scratch_dir,
                    force_copy=args.force_copy,
                    size_threshold_mb=args.size_threshold,
                    use_dask=args.use_dask
                )
            
            if issues is None:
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
    total_time = (datetime.now() - start_time).total_seconds()
    
    print(f"\n{'='*60}")
    print(f"FINAL SUMMARY:")
    print(f"Processing method: {processing_method}")
    print(f"Total time: {total_time:.1f} seconds ({total_time/60:.1f} minutes)")
    print(f"Files successfully processed: {total_files_processed}")
    print(f"Files with quality issues: {total_files_with_issues}")
    
    if total_files_processed > 0:
        print(f"Average time per file: {total_time/total_files_processed:.1f} seconds")
    
    return 1 if (files_with_errors or files_not_found) else 0

if __name__ == "__main__":
    sys.exit(main())