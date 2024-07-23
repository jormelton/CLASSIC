import os
import csv
import yaml

# Just used to keep track of what is in the repo.

def find_yaml_files(directory):
    """Recursively finds all .yaml files in the given directory."""
    return [os.path.join(root, file) for root, dirs, files in os.walk(directory) for file in files if file.endswith('.yaml')]

def extract_parent_folder(full_path):
    """Extracts the grandparent folder name from the full path."""
    parent_folder = os.path.dirname(full_path)
    gfolder = os.path.dirname(parent_folder)
    grandparent_folder = os.path.basename(gfolder)
    return grandparent_folder

def extract_site_info(yaml_file):
    """Extracts the 'name' and 'full_name' fields from a YAML file."""
    with open(yaml_file, 'r') as file:
        data = yaml.safe_load(file)
        foldername = extract_parent_folder(yaml_file)
        return data.get('name', ''), data.get('full_name', ''), data.get('lon', ''),data.get('lat', ''), data.get('biome'), data.get('start', ''), data.get('end', ''), data.get('peatland', ''),data.get('landscape_state', ''),data.get('doi', ''), foldername

def write_to_csv(data, csv_file='site_info.csv'):
    """Writes the extracted site info to a CSV file."""
    fieldnames = ['Name', 'Full Name', 'lon', 'lat','biome','start','end','peatland','landscape_state','doi','collection']
    sorted_data = sorted(data, key=lambda x: x[0])  # Sort the data by the 'Name' field
    with open(csv_file, mode='w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        for item in sorted_data:
            writer.writerow({'Name': item[0], 'Full Name': item[1], 'lon' : item[2], 
                             'lat': item[3],'biome': item[4], 'start': item[5],'end': item[6],'peatland': item[7],
                             'landscape_state': item[8],'doi': item[9], 'collection': item[10]})

if __name__ == "__main__":
    parent_directory = '/home/rjm001/CLASSIC/inputFiles'
    yaml_files = find_yaml_files(parent_directory)
    site_info_data = [(extract_site_info(file)) for file in yaml_files]
    write_to_csv(site_info_data)