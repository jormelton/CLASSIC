#!/bin/bash

# Set the directory path
directory=$1

# Loop through each subfolder in the directory
for folder in "$directory"/*; do
    # Check if the item is a directory
    if [ -d "$folder" ]; then
        # Loop through each .cdl file in the subfolder
        for cdfile in "$folder"/*init.cdl; do
            # Check if the item is a .cdl file
            if [ -f "$cdfile" ]; then
                # Use sed to replace 'float' with 'double'
                sed -i 's/float/double/g' "$cdfile"
                sed -i 's/double ipeatland/int ipeatland/g' "$cdfile"
                sed -i 's/SNMX/maxSNO3/g' "$cdfile"
                sed -i 's/int64/int/g' "$cdfile"
                sed -i 's/ipeatland = 0.0/ipeatland = 0/g' "$cdfile"
                sed -i 's/imoss = 0.0/imoss = 0/g' "$cdfile" 
                sed -i 's/.ncnew//g' "$cdfile"
                sed -i 's/nan/0.0/g' "$cdfile"
                sed -i 's/-999LL/-999/g' "$cdfile"
                sed -i '/\<gleafmas\>/d' "$cdfile"
                sed -i '/\<stemmass\>/d' "$cdfile"
                sed -i '/\<rootmass\>/d' "$cdfile" 
                sed -i '/\<ngleafmas\>/d' "$cdfile"
                sed -i 's/creation_date = .*/creation_date = "20241115" ;/' "$cdfile"
            fi
        done
    fi
done

echo "Finished processing all .cdl files in " $1 " subfolders."