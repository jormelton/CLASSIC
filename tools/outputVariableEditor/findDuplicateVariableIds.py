import xml.etree.ElementTree as ET
from collections import defaultdict
import argparse

def find_duplicate_ids_and_standard_names(filename):
    # Parse the XML file
    tree = ET.parse(filename)
    root = tree.getroot()
    
    # Initialize a defaultdict to store the IDs and their standardNames
    id_dict = defaultdict(list)
    
    # Iterate over each 'variable' element in the XML file
    for variable in root.findall('.//variable'):
        # Extract the 'id' attribute and the 'standardName' element's text
        id_value = variable.get('id')
        standard_name = variable.find('standardName').text
        
        # Store the ID and standardName in the defaultdict
        id_dict[id_value].append(standard_name)
    
    # Find and print duplicate IDs along with their standardNames
    for id_value, standard_names in id_dict.items():
        if len(standard_names) > 1:
            print(f"Error: Duplicate ID found: {id_value} with standardNames: {', '.join(standard_names)}")
    
    # Determine unused IDs
    used_ids = set(int(id) for id in id_dict.keys()) # Ensure IDs are integers
    max_id = max(used_ids, default=0)
    unused_ids = set(range(max_id + 1)) - used_ids
    if unused_ids:
        print(f"Unused IDs: {', '.join(map(str, unused_ids))}")

def main():
    # Create the parser
    parser = argparse.ArgumentParser(description='Find duplicate IDs and standard names in an XML file, and identify unused IDs.')
    # Add the file argument
    parser.add_argument('filename', type=str, help='The XML file to check for duplicate IDs and standard names, and to find unused IDs.')
    
    # Parse the arguments
    args = parser.parse_args()
    
    # Call the function with the file name from the command line
    find_duplicate_ids_and_standard_names(args.filename)

if __name__ == '__main__':
    main()
