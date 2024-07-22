import f90nml
import json
import sys
import argparse

# This section of code is used to adding the three positional arguments which 
# are displayed when -h or --help are invoked
# The four positional arguments (three for non-CanESM models) are the ones that are added 
# as arguments when this script is called so that the desired namelist is outputted
parser = argparse.ArgumentParser()
parser.add_argument("json_path", nargs='?', help="The path to the json file from which the relevant data and parameters will \n"
                    "be copied into the outputted namelist. If no path is given, a default is used")
parser.add_argument("namelist_path", nargs='?', help="The path where the outputted namelist will be located. If no path is given, it will be placed in the present directory")
parser.add_argument("model", nargs='?',help="The model that the user would like the namelist to be confirgured to. Current options are 9PFT, 12PFT, Canada, CanESM_9PFT. Not inputting one of the aformentioned options will result in the namelist being configured to the default model (9PFT)")
parser.add_argument("section_1_settings", nargs='?', help="Section 1 settings file path that is only used in CanESM namelists. If no argument is provided for a CanESM namelist, it tries the directory of this script. For non-CanESM models, this argument can be left blank since the file is never used even when provided as an argument")

args = parser.parse_args()

# Boolean variables used to select the model (9PFT is the default) for which the namelist will be created for.
# If any new models are added to the json which use new values, new boolean variables
# must also be created so that this script can able to create namelists for the
# new models
# model is the json key for the model chosen by the user to help the code retrieve values
# that are specific to the chose model
use_12PFT = False
use_9PFT = False
use_Canada = False
use_CanESM_9PFT = False
model = '9PFT'
CanESM_run = False

# These are the sub-parameters that are used later in this script to identify if a parameter in the json
# contains CTEM PFTs, CLASS PFTs, or other miscelaneous sub-paramters (ie Param1).
# If the names of any of these sub-parameters is renamed in the json, the user must also
# rename the sub-parameters here or use a different sub-parameters in order for the script
# to still be able to correctly identify every parameter within the inputted json file
class_pft_index = 'NdlTr-CLASS'
ctem_pft_index = 'NdlEvgTr'
param_index = 'Param1'
moss_index = 'Sphagnum'

# Detecting any file paths have been given as arguments in the call to this script. If so, the first
# path must be to the json file (input) and the second must be to the namelist file (output) and the third
# is the model to whih the namelist will be configured to. The fourth argument is the path to the 
# section 1 settings which is only used for CanESM namelists and can be left empty for non-CanESM models.
# If one or more of these arguments are missing, default file paths or models will be used instead
try:
    # The path to the json file to which the data will be read and the relevant parameters
    # will be copied to the namelist
    json_path = sys.argv[1]
    try:
        # The path to the namelist which will be outputted by this script with the relevant parameters
        # from the inputted json
        namelist_path = sys.argv[2]
        try:
            # The model chosen by the user and the key which will be used to retrieve model-specific
            # values from the json. If the argument does not match the model any of the models listed below,
            # the code uses the default model (9PFT).
            # The boolean CanESM run if the user has chosen a CanESM model, this boolean is used
            # later exclude the PFT basic values and include the section 1 settings
            # The section 1 settings file path is also defined in this section of code
            model = sys.argv[3]
            if model == '9PFT':
                use_9PFT = True
            elif model == '12PFT':
                use_12PFT = True
            elif model == 'Canada':
                use_Canada = True
            elif model == 'CanESM_9PFT':
                use_CanESM_9PFT = True
                CanESM_run = True
                # For CanESM runs, the code also looks to see if a fourth argument has been provided.
                # This fourth argument is the path to the section 1 settings file. If no path is provided,
                # a default file path is used 
                try:
                    CanESM_section1_settings = sys.argv[4]
                except IndexError:
                    CanESM_section1_settings = 'CanESM_settings.txt'
            else:
                use_9PFT = True
                model = '9PFT'
        except IndexError:
            use_9PFT = True
    except IndexError:
        # The default paths for namelist paths used if the user only provides the path to the json
        namelist_path = 'run_parameters.nml' 
        use_9PFT = True  
except IndexError:
    # The default paths for the json and namelist paths used if the user does not provide any arguments
    json_path = 'model_parameters.json'
    namelist_path = 'run_parameters.nml'
    use_9PFT = True

#Setting the key for default values in the json
default_model = 'Default'

# Reading in the namelist or creating one if it does not exist
f = open(namelist_path, "w")
    
# Opening the input json file, excluding the header, and reading variables
num_header_lines = 0
with open(json_path, 'r') as file:
    # Read lines until you find the line containing '#endheader'
    for line in file:
        num_header_lines += 1
        if '#endheader' in line:
            break
    # Read the rest of the file as JSON content
    json_content = file.read()

# This try-except exists due to JSONDecodeError errors reporting incorrect lines that the error 
# occurred because of the presence of the header in the json file which is not read by this script
# The except block fixes that issue triggering a ValueError containing the correct error line
try:
    # Parse the JSON content
    data = json.loads(json_content)
# Do not read the Decode errors as they display the incorrect line number due to the 
# presence of the header in the json. The ValueError that is raised
# in the following except block contains the correct that the Decode error was triggered in the json file
except json.decoder.JSONDecodeError as e:
    # Adding the total number of lines in the header onto the line that the
    # decode error claims was triggered to get the correct line that the error occured in the json
    # The script terminates once the error messages have been printed
    # This split in the second print statement is so that the incorrect line number is excluded
    actual_exc_line = num_header_lines + e.lineno
    print('%s has been triggered in line %d in json file, issue may be with preceding line of code' % (type(e).__name__,  actual_exc_line))
    print("Error description: ", str(e).split(":")[0])
    sys.exit()
        
# This variable is created to simplify the code used to retrieve the values from the json
starting_level = data["classicparams"]

# new_data is the dictionary which will store the data that will be added to the the namelist
new_data = {}
# Creating the classicparams section
new_data["classicparams"] = {}
# This variable is created to simplify the code used to retrieve add the PFT basic values from the json to new_data
new_starting_level = new_data["classicparams"]

# NOTE: data and starting_level are variables referring to the inputted json file. new_data and new_starting_level
# are variables referring to the outputted namelist. Any variables starting with new_ (ie new_data_array) always refer to the namelist.
# This is important to remember for the rest of the script as parameters and values are
# copied from the json to the namelist



# In the classic_params section of the json, there are two main levels that sections and parameters can be found, these two levels
# are starting_level_PFTbasic and PFTbasic_parameters. starting_level_PFTbasic is the level for
# classicPFTbasic and is only defined and invoked so that the code does not run through the classicparams section 
# which is on the same level. PFTbasic_parameters is the level containing the PFT basic paramters.

# first level = starting_level
# second level = section

# For CanESM runs, the values in classicPFTbasic are not included in the namelist
if not CanESM_run:
    #For non-CanESM runs, the classicPFTbasic is created
    new_data["classicPFTbasic"] = {}
    # The following two variables are created to simplify the code used to retrieve 
    # the PFT basic values from the json and add them to new_data
    starting_level_PFTbasic = data["classicPFTbasic"]
    # This variable is also used to simplify the code used to retrieve 
    # the PFT basic values from the new_data and add them to the namelist
    new_starting_level_PFTbasic = new_data["classicPFTbasic"]
    # This for-loop iterates through the classicPFTbasic section of the json and
    # retrieves the correct PFT basic values from the json depending on the chosen model
    # and adds them to new_data
    for PFTbasic_parameters in starting_level_PFTbasic:
        # Attempt to first add a value from the user-chosen model to the new_data
        try:
            new_starting_level_PFTbasic[PFTbasic_parameters] = starting_level_PFTbasic[PFTbasic_parameters][model] 
        # If no model-specific value exists, add the default value instead
        except KeyError:
            try:
                new_starting_level_PFTbasic[PFTbasic_parameters] = starting_level_PFTbasic[PFTbasic_parameters][default_model]
            # If there is no model-specific or default value, skip this value
            except KeyError:
                continue 
        except TypeError:
            continue

# NOTE: The following paragraph is a brief description of the variables used to define the levels
# of the json for the classicparams sections and what they each contain. These variables will be
# used in the extensively in the following sections of code

# In the classic_params section of the json, there are four main levels that sections and parameters can be found, these four levels
# are starting_level, section, paramter, and sub_parameter. starting_level is the level for
# classicparams and is only defined and invoked so that the code does not run through the classicPFTbasic section 
# which is on the same level. section is the level containing the two main sections: CTEM_params and physics_params
# as well as a four parameters: isc4, classpfts, ctempfts, and modelpft. parameter is the level
# containing the paramters located within CTEM_params and physics_params as well as the sub-parameters
# for the four parameters located paramters located in the section level. sub_parameter is the level
# which contains the sub-parameters for all the parameters located within CTEM_params and physics_params.
# sub_parameter is not invoked for the sections of code involving the four parameters located within
# the section level nor for parameters which have no sub-parameters

# ========================
# SPECIAL CASES: 
#
# first level = starting_level
# second level = section
# third level = parameter
# fourth level = sub_parameter
for section in starting_level:
    try:
        for parameter in starting_level[section]:
            new_data_array = []
            try:
                # Checking to see if parameter has Param1, Param2, etc as sub-parameters
                starting_level[section][parameter][param_index]
                for sub_parameter in starting_level[section][parameter]:
                        try:
                            if parameter in ["GROWYR", "ALDN", "ALWN", "ALDV", "ALWV"]:
                                # The code attempts to find an array specifically for the model selected by the user. If one exists,
                                # then that array is added to the namelist. If there is none, then the code looks to see if 
                                # there is a default array. If one exists, then that array is added to the namelist. 
                                # If there is no default array, the code moves on to the next sub_parameter.
                                try:
                                    temp_data_array = [float(num) for num in starting_level[section][parameter][sub_parameter][model].split(',')]
                                    new_data_array = new_data_array + temp_data_array
                                except KeyError:
                                    try:
                                        temp_data_array = [float(num) for num in starting_level[section][parameter][sub_parameter][default_model].split(',')]
                                        new_data_array = new_data_array + temp_data_array
                                    except KeyError:
                                        continue
                                # This except block is to handle comment variables which are excluded from the namelist
                                except TypeError:
                                    continue
                            else:
                                # The code attempts to find a value specifically for the model selected by the user. If one exists,
                                # then that value is added to the namelist. If there is none, then the code looks to see if 
                                # there is a default value. If one exists, then that value is added to the namelist. 
                                # If there is no default value, the code moves on to the next sub_parameter.
                                new_data_array.append(starting_level[section][parameter][sub_parameter][model])
                        except KeyError:
                            try:
                                new_data_array.append(starting_level[section][parameter][sub_parameter][default_model])
                            except KeyError:
                                continue
                        except TypeError:
                            continue
                # Add new_data_array to the namelist if it is not empty, this condition is to ensure
                # there is at least one value or array that is relevant to the user-selected model
                # Parameter is named as the key since it is the relevent variable in the namelist
                # and it also ensure no other unecessary sections are leaked into the namelist
                if len(new_data_array) > 0:
                    new_starting_level[parameter] = new_data_array  
            except (TypeError, KeyError) as e:
                pass
    except TypeError:
        pass
        
# ========================
# CLASS PFTs
#     
# first level = starting_level
# second level = section
# third level = parameter
# fourth level = sub_parameter
for section in starting_level:
    try:
        # The array to which the values of a parameter will be stored in. Once all relevant
        # values have been added, the array is added to the namelist
        new_data_array = []
        for parameter in starting_level[section]:
            try:
                # Checking to see if section has the CLASS level pfts as sub-parameters
                starting_level[section][class_pft_index]
                # The code attempts to find a value specifically for the model selected by the user. If one exists,
                # then that value is added to the namelist. If there is none, then the code looks to see if 
                # there is a default value. If one exists, then that value is added to the namelist. 
                # If there is no default value, the code moves on to the next parameter.
                try:
                    new_data_array.append(starting_level[section][parameter][model])
                except KeyError:
                    try:
                        new_data_array.append(starting_level[section][parameter][default_model]) 
                    except KeyError:
                        continue
            except KeyError:
                try:
                    # Checking to see if parameter has the CLASS level pfts as sub-parameters
                    starting_level[section][parameter][class_pft_index]
                    for sub_parameter in starting_level[section][parameter]:
                        # The code attempts to find a value specifically for the model selected by the user. If one exists,
                        # then that value is added to the namelist. If there is none, then the code looks to see if 
                        # there is a default value. If one exists, then that value is added to the namelist. 
                        # If there is no default value, the code moves on to the next sub_parameter.
                        try:
                            new_data_array.append(starting_level[section][parameter][sub_parameter][model])
                        except KeyError:
                            try:
                                new_data_array.append(starting_level[section][parameter][sub_parameter][default_model]) 
                            except KeyError:
                                continue
                        # This except block is to handle comment variables which are excluded from the namelist
                        except TypeError:
                            continue
                    # Add new_data_array to the namelist if it is not empty, this condition is to ensure
                    # there is at least one value that is relevant to the user-selected model
                    # Parameter is named as the key since it is the relevent variable in the namelist
                    # and it also ensure no other unecessary sections are leaked into the namelist
                    if len(new_data_array) > 0:
                        new_starting_level[parameter] = new_data_array
                        # new_data_array is emptied after it is added to the namelist
                        # to prevent the data from being added to another parameter 
                        new_data_array = []    
                except (TypeError, KeyError) as e:
                    pass
            except TypeError:
                pass
        # Add new_data_array to the namelist if it is not empty, this condition is to ensure
        # there is at least one value that is relevant to the user-selected model
        # Section is named as the key since it is the relevent variable in the namelist
        # and it also ensure no other unecessary sections are leaked into the namelist
        if len(new_data_array) > 0:
            new_starting_level[section] = new_data_array  
    except TypeError:
        pass

# ========================
# MOSSES:
# first level = starting_level
# second level = section
# third level = parameter
# fourth level = sub_parameter
for section in starting_level:
    try:
        # The array to which the values of a parameter will be stored in. Once all relevant
        # values have been added, the array is added to the namelist
        new_data_array = []
        for parameter in starting_level[section]:
            try:
                # Checking to see if section has the CLASS level pfts as sub-parameters
                starting_level[section][moss_index]
                # The code attempts to find a value specifically for the model selected by the user. If one exists,
                # then that value is added to the namelist. If there is none, then the code looks to see if 
                # there is a default value. If one exists, then that value is added to the namelist. 
                # If there is no default value, the code moves on to the next parameter.
                try:
                    new_data_array.append(starting_level[section][parameter][model])
                except KeyError:
                    try:
                        new_data_array.append(starting_level[section][parameter][default_model]) 
                    except KeyError:
                        continue
            except KeyError:
                try:
                    # Checking to see if parameter has the CLASS level pfts as sub-parameters
                    starting_level[section][parameter][moss_index]
                    for sub_parameter in starting_level[section][parameter]:
                        # The code attempts to find a value specifically for the model selected by the user. If one exists,
                        # then that value is added to the namelist. If there is none, then the code looks to see if 
                        # there is a default value. If one exists, then that value is added to the namelist. 
                        # If there is no default value, the code moves on to the next sub_parameter.
                        try:
                            new_data_array.append(starting_level[section][parameter][sub_parameter][model])
                        except KeyError:
                            try:
                                new_data_array.append(starting_level[section][parameter][sub_parameter][default_model]) 
                            except KeyError:
                                continue
                        # This except block is to handle comment variables which are excluded from the namelist
                        except TypeError:
                            continue
                    # Add new_data_array to the namelist if it is not empty, this condition is to ensure
                    # there is at least one value that is relevant to the user-selected model
                    # Parameter is named as the key since it is the relevent variable in the namelist
                    # and it also ensure no other unecessary sections are leaked into the namelist
                    if len(new_data_array) > 0:
                        new_starting_level[parameter] = new_data_array
                        # new_data_array is emptied after it is added to the namelist
                        # to prevent the data from being added to another parameter 
                        new_data_array = []    
                except (TypeError, KeyError) as e:
                    pass
            except TypeError:
                pass
        # Add new_data_array to the namelist if it is not empty, this condition is to ensure
        # there is at least one value that is relevant to the user-selected model
        # Section is named as the key since it is the relevent variable in the namelist
        # and it also ensure no other unecessary sections are leaked into the namelist
        if len(new_data_array) > 0:
            new_starting_level[section] = new_data_array  
    except TypeError:
        pass

# ========================
# CTEM PFTs
#
# first level = starting_level
# second level = section
# third level = parameter
# fourth level = sub_parameter
for section in starting_level:
    param_name = section
    try:
        # The array to which the values of a parameter will be stored in. Once all relevant
        # values have been added, the array is added to the namelist
        new_data_array = []
        # The default missing value is defined as 0
        default_missing_val = 0
        missing_val = default_missing_val
        for parameter in starting_level[section]:
            try:
                # Checking to see if section has the ctem pfts as sub-parameters
                starting_level[section][ctem_pft_index]
                # The code attempts to find a value specifically for the model selected by the user. If one exists,
                # then that value is added to the namelist. If there is none, then the code looks to see if 
                # there is a default value. If one exists, then that value is added to the namelist. 
                # If there is no default value, the code moves on to the next parameter.
                try:
                    new_data_array.append(starting_level[section][parameter][model])
                except KeyError:
                    try:
                        new_data_array.append(starting_level[section][parameter][default_model])
                    except KeyError:
                        continue
                # This section of code handles adding the missing values for each model
                finally:
                    # This if-statement is due to isc4 having False for the missing values
                    # rather than 0
                    if section == "isc4":
                        missing_val = False
                    # This if-statement is due to ctempfts not having missing values
                    if section != "ctempfts":
                        # This section of code handles adding the missing values for the ctem pfts for each
                        # model with missing_val being added when the length of new_data_array is one below when a missing
                        # value needs to be added
                        if use_Canada:
                            if (len(new_data_array) == 10 or len(new_data_array) == 18):
                                new_data_array.extend([missing_val, missing_val]) 
                            elif (len(new_data_array) == 15):
                                new_data_array.append(missing_val) 
                        elif use_12PFT:
                            if (len(new_data_array) == 2 or len(new_data_array) == 8 or len(new_data_array) == 14):
                                new_data_array.append(missing_val) 
                        else: 
                            if (len(new_data_array) == 2 or len(new_data_array) == 8 or len(new_data_array) == 11):
                                new_data_array.append(missing_val)        
            except KeyError:
                try:
                    # Checking to see if parameter has the ctem pfts as sub-parameters
                    starting_level[section][parameter][ctem_pft_index]
                    for sub_parameter in starting_level[section][parameter]:
                        # The code attempts to find a value specifically for the model selected by the user. If one exists,
                        # then that value is added to the namelist. If there is none, then the code looks to see if 
                        # there is a default value. If one exists, then that value is added to the namelist. 
                        # If there is no default value, the code moves on to the next sub_parameter.
                        try:
                            new_data_array.append(starting_level[section][parameter][sub_parameter][model])
                        except KeyError:
                            try:
                                new_data_array.append(starting_level[section][parameter][sub_parameter][default_model])
                            except KeyError:
                                continue
                        # This section of code handles adding the missing values for the ctem pfts for each
                        # model with missing_val being added when the length of new_data_array is one below when a missing
                        # value needs to be added
                        finally:
                            if use_Canada:
                                # May need to change to this:
                                # len(new_data_array) == 17 instead of 18
                                if (len(new_data_array) == 10 or len(new_data_array) == 18):
                                    if (len(new_data_array) == 18 and (parameter == "dryseasonmin" or parameter == "dryseasonmax")):
                                        new_data_array.extend([99.9, missing_val]) 
                                    else:
                                        new_data_array.extend([missing_val, missing_val]) 
                                elif (len(new_data_array) == 15):
                                    new_data_array.append(missing_val) 
                            elif use_12PFT:
                                if (len(new_data_array) == 2 or len(new_data_array) == 8 or len(new_data_array) == 14):
                                    new_data_array.append(missing_val) 
                            else: 
                                if (len(new_data_array) == 2 or len(new_data_array) == 8 or len(new_data_array) == 11):
                                    new_data_array.append(missing_val) 
                except (TypeError, KeyError) as e:
                    pass
                else:
                    # Add new_data_array to the namelist if it is not empty, this condition is to ensure
                    # there is at least one value or array that is relevant to the user-selected model
                    # Parameter is named as the key since it is the relevent variable in the namelist
                    # and it also ensure no other unecessary sections are leaked into the namelist
                    # This condition is currently used so that the peatland parameters are not
                    # added to non-12 PFT runs
                    if len(new_data_array) > 0:
                        new_starting_level[parameter] = new_data_array 
                        # new_data_array is emptied after it is added to the namelist
                        # to prevent the data from being added to another parameter 
                        new_data_array = []
                        missing_val = default_missing_val
        # Add new_data_array to the namelist if it is not empty, this condition is to ensure
        # there is at least one value or array that is relevant to the user-selected model
        # Section is named as the key since it is the relevent variable in the namelist
        # and it also ensure no other unecessary sections are leaked into the namelist
        if len(new_data_array) > 0:
            new_starting_level[section] = new_data_array 
            # new_data_array is emptied after it is added to the namelist
            # to prevent the data from being added to another parameter 
            new_data_array = []
            missing_val = default_missing_val
    except TypeError as e:
        pass

# ========================
# GENERIC/SIMPLE PARAMS:
#
# first level = starting_level
# second level = section
# third level = parameter
for section in starting_level:
    if section in new_starting_level:
        continue
    try:
        for parameter in starting_level[section]:
            if parameter in new_starting_level:
                continue
            # Initially attempts to find a value specifically for the model selected by the user. If one exists,
            # then that value is added to the namelist. If there is none, then the code looks to see if 
            # there is a default value. If one exists, then that value is added to the namelist. 
            # If there is no default value, the code moves on to the next parameter.
            try:
                new_starting_level[parameter] = starting_level[section][parameter][model]
            except KeyError:
                try:
                    new_starting_level[parameter] = starting_level[section][parameter][default_model]
                except KeyError:
                    continue  
            # This except block is to handle comment variables which are excluded from the namelist
            except TypeError:
                pass   
    except TypeError:
        pass

   
# Setting the namelist to be namelist_path
nml = f90nml.read(namelist_path)

# For non-CanESM runs, all classicPFTbasic parameters in new_data are added to the classicPFTbasic section in the namelist 
if not CanESM_run:
    nml['classicPFTbasic'] = new_starting_level_PFTbasic

# Adds all the classicsparams parameters in new_data to the classicparams section in the namelist
nml['classicparams'] = new_starting_level
    
# Increasing the column width to ensure there are no line breaks for the longer arrays
nml.column_width = 1000

# Writing all parameters to output nml file
nml.write(namelist_path, force=True)

# Closing the namelist file now that the namelist contents have been added in
# (apart from the section 1 settings for CanESM runs)
f.close()

# Reading the section 1 settings from CanESM_section1_settings, this is only done for CanESM runs.
# The section 1 settings are written at the beginning of the file with the rest of the existing namelist
# written afterwards. This code is at the end of the script as having it before the rest of the namelist
# results in the section 1 part being converted to due to the call to f90nml.read. To preserve
# the original format of section 1 settings, the code is placed here after the rest of the namelist
# has been written
if CanESM_run:
    namelist = open(namelist_path, "r+")
    section_2 = namelist.read()
    namelist.seek(0)
    with open(CanESM_section1_settings, 'r') as file:
        # Read lines until you find the line containing '#End Section 1'
        for line in file:
            if 'End Section 1' in line:
                namelist.write(section_2)
                file.close()
                break
            namelist.write(line)
        # Read the rest of the file as JSON content
    namelist.close()