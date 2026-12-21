# -*- coding: utf-8 -*-
"""
Revision 1.2
December 21, 2026
Michigan Technological University
1400 Townsend Dr.
Houghton, MI 49931
"""
##############################
# Import Necessary Libraries #
##############################
import src.atom_typing.log_processor.read_atom_typing as read_atom_typing
import src.atom_typing.log_processor.keywords as keywords
import src.glob_wildcards as glob_wildcards
import src.io_functions as io_functions
import matplotlib.pyplot as plt
import glob
import time
import os
import ast
import re


#############################################################
# Function to import file from path useage:                 #
#  module = import_file('path/to/file/default_density.py')  #
#  print(module.mode) # print mode dict                     #
#############################################################
def import_file(path):
    from importlib import util
    root = os.path.basename(path)
    root = root[:root.rfind('.')]
    spec = util.spec_from_file_location(root, path)
    module = util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module  


# Tables and individual values available from the atom typing logfile
logger_tables = {'clusters', 'rings', 'ringed_clusters', 'fused_ringed_clusters',
                 'hybridizations', 'bond_order', 'bond_length', 'atom_bond_order',
                 'atom_types_tally', 'by_products_tally'}
logger_fields = logger_tables | {'filename', 'wildcards', 'numeric', 'elements',
                                 'mass', 'volume', 'density', 'lx', 'ly', 'lz'}
logger_functions = {'len': len, 'min': min, 'max': max, 'sum': sum, 'abs': abs}


# Convert an index or slice into a dictionary key or list index
def get_logger_index(node):
    if isinstance(node, ast.Index): node = node.value  # Python 3.7 and 3.8
    if isinstance(node, ast.Slice):
        parts = []
        for part in (node.lower, node.upper, node.step):
            value = None if part is None else ast.literal_eval(part)
            if value is not None and type(value) is not int: raise ValueError
            parts.append(value)
        return slice(*parts)

    # Allow both rings[6][all] and rings[6]['all']
    if isinstance(node, ast.Name) and node.id == 'all': return 'all'
    key = ast.literal_eval(node)
    if type(key) not in (int, float, str): raise ValueError
    return key


# Read one logger entry. Missing values remain None to preserve column alignment.
def get_logger_value(logfile, string):
    string = string.strip()
    string = keywords.shortcuts.get(string, string).strip()
    try:
        if string.startswith('CharYield:'):
            mass_initial = float(string.split(':', 1)[1])
            return round(100*(logfile.mass/mass_initial), 4)

        if len(string) > 2048: return None
        node = ast.parse(string, mode='eval').body
        function = None

        # Check for a single supported command such as len(clusters)
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name): return None
            if len(node.args) != 1 or node.keywords: return None
            function = logger_functions[node.func.id]
            node = node.args[0]

        # Collect nested indices from the outside in
        indices = []
        while isinstance(node, ast.Subscript):
            indices.append(get_logger_index(node.slice))
            node = node.value

        # Read only approved logfile fields, then apply indices in reverse order
        if not isinstance(node, ast.Name) or node.id not in logger_fields: return None
        value = vars(logfile)[node.id]
        for index in reversed(indices):
            if not isinstance(value, (dict, list, tuple, str)): return None
            value = value[index]

        if function is not None: value = function(value)
        return value
    except (KeyError, IndexError, TypeError, ValueError, SyntaxError, ArithmeticError, RecursionError):
        return None


##################################################################
# Function meant for expanding a table find all logger keywords  #
# in that table. This is used when a keyword in logger is set to #
# 'expand-table:TABLENAME', where 'TABLENAME' could be:          #
#    'rings'           -> 'expand-table:rings'                   #
#    'clusters'        -> 'expand-table:clusters'                #
#    'hybridizations'  -> 'expand-table:hybridizations'          #
#    'ringed_clusters' -> 'expand-table:ringed_clusters'         #
#    :                 -> :                                      #
##################################################################
def expand_table(table, dict_name):
    all_table = []
    for valueID0 in table:
        for valueID1 in table[valueID0]:
            # ring's dictionary may be nested  "3-deep"
            if isinstance(table[valueID0][valueID1], dict):
                for valueID2 in table[valueID0][valueID1]:
                    all_table.append(f"{dict_name}[{valueID0!r}][{valueID1!r}][{valueID2!r}]")
            else: # every other dictionary will be nested "2-deep"
                all_table.append(f"{dict_name}[{valueID0!r}][{valueID1!r}]")
    return all_table

################################################################
# Function to parse logger string for keywords. This function: #
#  - checks and removes any duplicates                         #
#  - expands tables via the 'expand-table:TABLENAME' string    #
################################################################
def parse_logger(string, logfiles, log):
    # String newline characters from start and end of logger and the replace
    # all newline characters with a ',' incase users forget to place a comma 
    # at the end of a line
    string = string.strip()
    string = string.replace('\n', ',') 
    
    # Start parsing
    header = []
    for word in string.split(','):
        if word == '': continue
        word = word.strip()
        # use expand table method
        if word.startswith('expand-table:'):
            table = word.split(':')[-1].strip()
            if table not in logger_tables:
                log.warn(f'WARNING unsupported logger table: {table}')
                continue
            for file in logfiles:
                table_dict = vars(logfiles[file]).get(table, {})
                try:
                    all_table = expand_table(table_dict, table)
                    for keyword in all_table:
                        if keyword not in header:
                            header.append(keyword)
                except: log.warn(f'WARNING {word} failed for some reasons')
                    
        # simply append word if not already logged
        else:
            if word not in header and word != '':
                header.append(word)
            else: log.warn(f'WARNING {word} was duplicated in logger. Using first instance of {word}')
    return header


#########################################################################
### Main function to perform all atom-typing logfile processing tasks ###
#########################################################################
def main(mode, savefig=True, dpi=300, log_clear=True, log=None): 
    start_time = time.time()
    
    #------------------------------------------------------------------------------#
    # Configure log (default is level='production', switch to 'debug' if debuging) #
    #------------------------------------------------------------------------------#
    if log is None: log = io_functions.LUNAR_logger()
    log.configure(level='production', print2console=True, write2log=True)
    if log_clear: log.clear_all()
    
    #--------------------------------------#
    # Read in all log files into logs list #
    #--------------------------------------#
    files = glob.glob(mode['logfile']); logfiles = {}
    if files:
        for file in files:
            if not os.path.isfile(file): continue

            if os.path.basename(file) == os.path.basename(mode['newfile']) + '.log.lunar':
                log.warn(f'WARNING matched output logfile {file}. Skipping file')
                continue
            
            # Read logfile and perform some wildcard magic and get the most numeric value from the wildcards
            logfile = read_atom_typing.logfile(file)
            wildcards = glob_wildcards.get_glob_wildcards(mode['logfile'], file)
            numeric = glob_wildcards.get_numeric_wildcard(wildcards)
            logfile.filename = os.path.basename(file)
            logfile.wildcards = wildcards
            logfile.numeric = numeric 
            logfiles[file] = logfile
        
    if not logfiles:
        log.warn(f'WARNING no input logfiles to process for {mode["logfile"]}')
        return [], [], {}
    
    #------------------------#
    # Sort files accordingly #
    #------------------------#
    # Sort files in ascending order
    sorted_files = list(logfiles.keys())
    direction = mode['sorting_direction']
    if mode['sorting_method'] == 'sort':
        log.out(f'Sorting {len(sorted_files)} loaded files in {direction} direction, with Python "sorted()" function ...')
        sorted_files = sorted(sorted_files)
    elif mode['sorting_method'] == 'natsort':
        log.out(f'Sorting {len(sorted_files)} loaded files in {direction} direction, with natsorts "natsorted()" function ...')
        from natsort import natsorted
        sorted_files = natsorted(sorted_files)
    elif mode['sorting_method'] == 'numericsort' or mode['sorting_method'].startswith('wildcards['):
        method = mode['sorting_method']
        if method != 'numericsort':
            match = re.fullmatch(r'wildcards\[\s*([+-]?\d+)\s*\]', method)
            if match is None:
                log.error(f'ERROR invalid wildcard index in {method}')
                return [], [], {}
            index = int(match.group(1))

        # Sort numbers and strings separately. Keep missing values last in both directions.
        def sort_key(item):
            value = item[1]
            if isinstance(value, (int, float)): return (0, value)
            return (1, value)

        present = []
        missing = []
        for filename in sorted(sorted_files):
            logfile = logfiles[filename]
            if method == 'numericsort':
                value = logfile.numeric
            else:
                try: value = logfile.wildcards[index]
                except IndexError: value = None
            if value is None or value == '': missing.append(filename)
            else: present.append((filename, value))

        if missing:
            log.warn(f'WARNING {len(missing)} files have no value for {method}. Placing them last.')
        present.sort(key=sort_key, reverse=(direction == 'descending'))
        sorted_files = [filename for filename, value in present] + missing
        log.out(f'Sorting {len(sorted_files)} loaded files in {direction} direction using {method} ...')
    else:
        log.error(f'ERROR sorting method {mode["sorting_method"]} is not supported')
        
    # Reverse the list if user wants descending order
    if direction == 'descending' and mode['sorting_method'] in ('sort', 'natsort'):
        sorted_files.reverse()
        
    #-------------------------------------------#    
    # Parse logger string and get values to log #
    #-------------------------------------------#
    log.out('Checking logger for consistency ...')
    header = parse_logger(mode['logger'], logfiles, log)
    
    # Get values for each logfile in the original header order
    values = []
    for file in sorted_files:
        logfile = logfiles[file]
        logfile_values = []
        for string in header:
            value = get_logger_value(logfile, string)
            logfile_values.append(value)
        values.append(logfile_values)
        
    #-----------------------------------------------------------------------#
    # Setting up directories and where to  write final files and results to #
    #-----------------------------------------------------------------------#
    # Find present working directory
    pwd = os.getcwd()
    
    # Find/create paths to store code results
    path = os.path.join(pwd, mode['parent_directory'])
    
    # Only a leading 'logfile' path component selects the input directory
    if mode['parent_directory'].replace('\\', '/').split('/')[0] == 'logfile':
        log.out('Using path from 1st file in glob file list to set parent_directory ...')
        first_file = list(logfiles.keys())[0]
        
        # get_dir_from_topofile() uses 'topofile' instead of 'logfile'. So need to replace
        parent_directory = mode['parent_directory']
        parent_directory = parent_directory.replace('logfile', 'topofile', 1) 
        path = io_functions.get_dir_from_topofile(first_file, parent_directory)
        
    # Check if path exits. IF not create
    if not os.path.isdir(path): 
        os.makedirs(path, exist_ok=True)
        
    # Change the current working directory to path so all files get written to that directory
    try:
        os.chdir(path)
        
        #------------------------#
        # Write logged .csv file #
        #------------------------#
        try:
            with open(mode['newfile']+'.csv', 'w') as f:
                f.write('{}\n'.format(', '.join(header)))
                for logfile_values in values:
                    row = []
                    for value in logfile_values:
                        if isinstance(value, (float, int)):
                            value = str(value)
                        elif isinstance(value, (list, tuple)):
                            value = ' '.join([str(i) for i in value])
                        else: value = str(value)
                        row.append(value)
                    f.write('{}\n'.format(', '.join(row)))
        except: log.warn(f'WARNING could not save {mode["newfile"]+".csv"}. Likely opened by another program')
                
        #-------------------------------#
        # Invert data and generate plot #
        #-------------------------------#
        # Invert data
        index_map = {n:i for n, i in enumerate(header)}
        data = {i:[] for i in header}
        for logfile_values in values:
            for n, value in enumerate(logfile_values):
                data[index_map[n]].append(value)
        
        # Set up x and y plotting
        dependent_variables = mode['dependent_variables']
        independent_variable = mode['independent_variable']
        if dependent_variables and independent_variable:
            log.out('\n\nSetting up plotting option ...')
            if dependent_variables.strip() == 'logger':
                yvalues = header
            else: 
                yvalues = parse_logger(dependent_variables, logfiles, log)
            
            # Start plotting
            fig, ax = plt.subplots(figsize=(6, 4))
            for string in yvalues:
                xvalue = independent_variable.strip()
                yvalue = string.strip()
                if xvalue == yvalue: continue
                try:
                    if xvalue in data:
                        x = data[xvalue]
                    else:
                        x = [get_logger_value(logfiles[file], xvalue)
                             for file in sorted_files]
    
                    y = data[yvalue]
                    if len(x) != len(y):
                        continue
                    elif not all(isinstance(i, (int, float)) for i in x) or not all(isinstance(i, (int, float)) for i in y):
                        continue
                    else:
                        ax.plot(x, y, '-', lw=2, label=string)
                except:
                    log.warn(f'WARNING X={independent_variable} or Y={string} could not be plotted. This may happen for a few reasons:')
                    log.out('  - Perhaps something was mispelled')
                    log.out('  - Perhaps it wasnt in the logger')
                    log.out('  - Perhaps values are non-numeric')
                    log.out('  - Perhaps length of X- and Y- arrays are different')
            try:
                ax.set_xlabel(independent_variable)
                if ax.lines: ax.legend(loc='lower right', bbox_to_anchor=(1, 0), fancybox=True, ncol=1, fontsize=8)
            except: pass
            plt.show()
            if savefig:
                try: fig.savefig(mode['newfile']+'.jpeg', dpi=dpi)
                except: log.warn(f'WARNING could not save {mode["newfile"]+".jpeg"}. Likely opened by another program')
    
    
        #--------------------------------------#
        # Wrap up the execution of this script #
        #--------------------------------------#    
        
        # Print file locations
        log.out(f'\n\nAll outputs can be found in {path} directory')
        
        # Print completion of code
        log.out('\n\nNormal program termination\n\n')
        
        # Script run time
        execution_time = (time.time() - start_time)
        log.out('Execution time in seconds: ' + str(execution_time))
        
        # Show number of warnings and errors
        log.out_warnings_and_errors()
        
        # Write log file
        try:
            log.write_logged(mode['newfile']+'.log.lunar')
        except OSError as e:
            log.warn(f'WARNING could not save {mode["newfile"]+".log.lunar"} ({e})')
            
    # Change back to the intial directory to keep directory free for deletion
    finally:
        os.chdir(pwd)
    return header, values, data