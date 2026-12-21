# -*- coding: utf-8 -*-
"""
@author: Josh Kemppainen
Revision 1.1
December 21, 2026
Michigan Technological University
1400 Townsend Dr.
Houghton, MI 49931


https://xgeometry.com/formulas/hexagon
"""
##############################
# Import Necessary Libraries #
##############################
import src.sheet_builder.misc_functions as misc_functions
import src.misc_setting_string_to_dict as string_to_dict
import math




###############################################
# Function for cutting out atoms in a lattice #
###############################################
def cut(atoms, box, bond_length, plane, sheet_edgetype, cutter, log):    
    # Finding some defaults
    lx = box['xhi'] - box['xlo']
    ly = box['yhi'] - box['ylo']
    lz = box['zhi'] - box['zlo']
    cx = (box['xhi'] + box['xlo'])/2
    cy = (box['yhi'] + box['ylo'])/2
    cz = (box['zhi'] + box['zlo'])/2
    tol = bond_length/6
    a = bond_length*(math.sqrt(3)/2)
    log.out('  Box dimensions (lx, Ly, Lz)    : {:10.6f}, {:10.6f}, {:10.6f}'.format(lx, ly, lz))
    log.out('  Box center (cx, cy, cz)        : {:10.6f}, {:10.6f}, {:10.6f}'.format(cx, cy, cz))

    
    # Find the centroid of all atoms
    xs, ys, zs = [], [], []  # {molid:[xs]}, {molid:[ys]}, {molid:[zs]}
    for i in atoms:
        atom = atoms[i]
        molid = atom.molid
        xs.append(atom.x)
        ys.append(atom.y)
        zs.append(atom.z)
    xc = sum(xs)/len(atoms)
    yc = sum(ys)/len(atoms)
    zc = sum(zs)/len(atoms)
    log.out('  Atoms centroid (x, y, z)       : {:10.6f}, {:10.6f}, {:10.6f}'.format(xc, yc, zc))
    
    
    # Find atoms atoms distance from centroid to determine center ring centroid
    dist2centroid = {} # {atomID:distance-to-centroid}
    for i in atoms:
        atom = atoms[i]
        x = atom.x
        y = atom.y
        z = atom.z
        dist2centroid[i] = misc_functions.compute_distance(x, y, z, xc, yc, zc)

    # The 6 nearest atoms to the centroid are the atoms of the central ring
    dist2centroid = dict(sorted(dist2centroid.items(), key=lambda x: x[1]))
    center_ring_atoms = list(dist2centroid.keys())[:6]
    rxs, rys, rzs = [], [], []
    for i in center_ring_atoms:
        #atom = atoms[i].atomtype = 'O'
        atom = atoms[i]
        rxs.append(atom.x)
        rys.append(atom.y)
        rzs.append(atom.z)
    
    # Find centroid of central ring (default to global centroid if all no atoms where found)
    if rxs and rys and rzs:
        rxc = sum(rxs)/len(rxs)
        ryc = sum(rys)/len(rys)
        rzc = sum(rzs)/len(rzs)
    else:
        rxc = xc
        ryc = yc
        rzc = zc
    log.out('  Center ring centroid (x, y, z) : {:10.6f}, {:10.6f}, {:10.6f}'.format(rxc, ryc, rzc))

    
    current_atoms = {i for i in atoms}
    delete_atoms = set()
    for string in cutter:
        settings = get_setting(string, lx, ly, lz, cx, cy, cz, bond_length, rxc, ryc, rzc, a)
        if 'shape' not in settings:
            log.warn(f'  WARNING shape was not set in cutter string "{string}". Skipping cutting operation')
            continue

        shape = settings['shape']
        del settings['shape']
        log.out(f'\n  Starting "{shape}" cutting operation:')
        if shape in ['h', 'hex', 'hexagon']:
            # Define defaults to this cutting options
            parms = {'plane': plane,  # This NEEDS to be the first key, so updates happen in the correct ordering
                     'theta': 'hexagon',
                     'len': max(lx, ly, lz),
                     'del': 'in',
                     'tol': tol,
                     'rxc': rxc,
                     'ryc': ryc,
                     'rzc': rzc,
                     'sx': 0.0,
                     'sy': 0.0,
                     'sz': 0.0,
                     'a': 2*bond_length}
            
            # Set theta's based on plane, edge type, and desired cut-out shape
            shapes = {'h':'hexagon',
                      's': 'snowflake',
                      'hex':'hexagon',
                      'snow': 'snowflake',
                      'flake': 'snowflake'}
            thetas = {('xy', 'armchair', 'hexagon')   : 0.0,
                      ('xy', 'armchair', 'snowflake') : 30.0,
                      ('xy', 'zigzag',   'hexagon')   : 30.0,
                      ('xy', 'zigzag',   'snowflake') : 0.0,
                      
                      ('xz', 'armchair', 'hexagon')   : 0.0,
                      ('xz', 'armchair', 'snowflake') : 30.0,
                      ('xz', 'zigzag',   'hexagon')   : 30.0,
                      ('xz', 'zigzag',   'snowflake') : 0.0,
                      
                      ('yz', 'armchair', 'hexagon')   : 30.0,
                      ('yz', 'armchair', 'snowflake') : 0.0,
                      ('yz', 'zigzag',   'hexagon')   : 0.0,
                      ('yz', 'zigzag',   'snowflake') : 30.0}
            
            # Set up defaults based on plane
            if parms['plane'] == 'xy':
                parms['len'] = lz                
            elif parms['plane'] == 'xz':
                parms['len'] = ly
            elif parms['plane'] == 'yz':
                parms['len'] = lx
            else:
                log.error(f'ERROR plane={parms["plane"]} is not suppported. Supported planes are: "xy" or "xz" or "yz"')
            
            # Update defaults based on user settings
            log.out('    Center ring centroid will be subtracted from positions')
            for key in parms:
                # User-defined settings
                if key in settings:
                    value = settings[key]
                    
                    # check if theta is 'hexagon' or 'snowflake' and update accordingly
                    if key == 'theta' and not isinstance(value, (int, float)):
                        if value in shapes: value = shapes[value] # shorr cut names
                        key2thetas = (parms['plane'], sheet_edgetype, value)
                        if key2thetas in thetas:
                            value = thetas[key2thetas]
                        else: value = 0    
                    log.out('    User-defined  setting : {}={}'.format(key, value))
                    parms[key] = value
                
                # Default settings
                else:
                    value = parms[key]
                    
                    # check if theta is 'hexagon' or 'snowflake' and update accordingly
                    if key == 'theta' and not isinstance(value, (int, float)):
                        if value in shapes: value = shapes[value] # shorr cut names
                        key2thetas = (parms['plane'], sheet_edgetype, value)
                        if key2thetas in thetas:
                            value = thetas[key2thetas]
                        else: value = 0     
                        parms[key] = value
                    log.out('    Using-default setting : {}={}'.format(key, value))

            
            # Find atoms inside hex and then add to atoms to delete
            inside_atoms = find_hex_atoms(atoms, parms)
            
            # Set which atoms to delete
            if parms['del'] == 'in':
                delatoms = inside_atoms
                delete_atoms.update(delatoms) 
                log.out('    Number of found atoms : {}'.format(len(delatoms)))
            elif parms['del'] == 'out':
                delatoms = current_atoms - inside_atoms
                delete_atoms.update(delatoms)
                log.out('    Number of found atoms : {}'.format(len(delatoms)))
            else:
                log.error(f'ERROR del={parms["del"]} is not supported. Only "in" or "out" is supported')
    
    # Go through and delete atoms
    for i in delete_atoms:
        del atoms[i]
    
    return atoms


###########################################################
# Function for finding atoms inside an "extruded hexagon" #
###########################################################
def find_hex_atoms(atoms, parms):
    # Determine rotation (if any to apply to atoms)
    rotation = parms['theta']
    phi, theta, psi = 0, 0, 0
    if parms['plane'] == 'xy':
        psi = rotation
    elif parms['plane'] == 'xz':
        theta = rotation
    elif parms['plane'] == 'yz':
        phi = rotation
    RzRy = misc_functions.matrix_by_matrix(misc_functions.Rz(psi), misc_functions.Ry(theta))
    RzRyRx = misc_functions.matrix_by_matrix(RzRy, misc_functions.Rx(phi))


    # Calculate hexagon vertex distance and start labeling atoms. Hexagon's 3 principal axis:
    #    r
    #   /
    #  /
    # *------ q
    #  \
    #   \
    #    s
    # which will be used as q, r, and s below
    hex_radius = parms['a'] - parms['tol']
    hex_height = parms['len']/2
    inside_atoms = set()
    x0 = parms['rxc'] + parms['sx']
    y0 = parms['ryc'] + parms['sy']
    z0 = parms['rzc'] + parms['sz']
    for i in atoms:
        atom = atoms[i]
        x = atom.x - x0
        y = atom.y - y0
        z = atom.z - z0
        
        if rotation != 0:
            x, y, z = misc_functions.vector_by_matrix(RzRyRx, [x, y, z])
        
        if parms['plane'] == 'xy':
            # Compute axial hex coordinates
            q = (x*math.sqrt(3)/3 - y/3)
            r = (y*2/3)
            s = -q - r
            
            # Keep atoms inside hex 
            if max(abs(q), abs(r), abs(s)) <= hex_radius and abs(z) <= hex_height:
                inside_atoms.add(i)
                
        elif parms['plane'] == 'xz':
            # Compute axial hex coordinates
            q = (x*math.sqrt(3)/3 - z/3)
            r = (z*2/3)
            s = -q - r
            
            # Keep atoms inside hex 
            if max(abs(q), abs(r), abs(s)) <= hex_radius and abs(y) <= hex_height:
                inside_atoms.add(i)
                
        elif parms['plane'] == 'yz':
            # Compute axial hex coordinates
            q = (y*math.sqrt(3)/3 - z/3)
            r = (z*2/3)
            s = -q - r
            
            # Keep atoms inside hex 
            if max(abs(q), abs(r), abs(s)) <= hex_radius and abs(x) <= hex_height: 
                inside_atoms.add(i)

    return inside_atoms


########################################
# Function to get settings from string #
########################################
def get_setting(string, lx, ly, lz, cx, cy, cz, r0, rxc, ryc, rzc, a):    
    # Setup dictionary of internally computed variables for parsing cutter strings
    variables = {'a':   a,
                 'r0':  r0,
                 'lx':  lx,
                 'ly':  ly,
                 'lz':  lz,
                 'cx':  cx,
                 'cy':  cy,
                 'cz':  cz,
                 'rxc': rxc,
                 'ryc': ryc,
                 'rzc': rzc}
    
    # Call get misc settings
    settings = string_to_dict.get_misc_setting(string, variables)
    return settings


if __name__ == '__main__':

    # Define simulation box dimensions
    lx = 100
    ly = 200
    lz = 300

    # Define simulation box center
    cx = 10
    cy = 20
    cz = 30

    # Define center ring centroid
    rxc = 40
    ryc = 50
    rzc = 60

    # Define bond length and apothem
    r0 = 2
    a = 3

    # Define test cutter strings
    strings = [
        # Test direct variable assignments
        'shape=hexagon; len=lx; sx=cx; sy=cy; sz=cz; a=r0',
        'shape=hexagon; len=ly; rxc=rxc; ryc=ryc; rzc=rzc',
        'shape=hexagon; len=lz; a=a; tol=r0',

        # Test addition and subtraction
        'shape=hexagon; sx=lx+cx; sy=ly+cy; sz=lz+cz',
        'shape=hexagon; sx=lx-cx; sy=ly-cy; sz=lz-cz',
        'shape=hexagon; sx=rxc-cx; sy=ryc-cy; sz=rzc-cz',

        # Test multiplication and division
        'shape=hexagon; len=lx/2; sx=2*r0; sy=3*r0; sz=4*r0',
        'shape=hexagon; len=ly/4; sx=2*a; sy=3*a; sz=4*a',
        'shape=hexagon; len=lz/3; a=10*r0; tol=r0/2',

        # Test negative variables
        'shape=hexagon; sx=-cx; sy=-cy; sz=-cz',
        'shape=hexagon; sx=-2*r0; sy=-3*a; sz=-(lx/2)',

        # Test combined mathematical operations
        'shape=hexagon; sx=(lx+ly)/2; sy=(ly+lz)/2; sz=(lx+lz)/2',
        'shape=hexagon; sx=2*(cx+r0); sy=3*(cy-a); sz=(cz+rzc)/2',
        'shape=hexagon; len=lx-2*r0; a=3*(r0+a); tol=r0/4',

        # Test lists and tuples
        'shape=hexagon; test1=[lx, ly, lz]; test2=(cx, cy, cz)',
        'shape=hexagon; test1=[lx/2, ly/2, lz/2]; test2=(2*r0, 3*a)',
        'shape=hexagon; test1=rxc,ryc,rzc',

        # Test strings, integers, floats and scientific notation
        'shape=hexagon; plane=xy; theta=snowflake; del=in',
        'shape=hexagon; plane=xz; theta=30; del=out; tol=1e-5',
        'shape=hexagon; plane=yz; theta=60; a=2.5; tol=1/4',

        # Test mathematical constants
        'shape=hexagon; theta=pi/2; sx=2*pi; sy=e; sz=pi*r0',

        # Test unsupported expressions
        'shape=hexagon; sx=unknown; sy=1/0; sz=max(lx,ly)',
    ]

    # Loop through test cutter strings
    for n, string in enumerate(strings, 1):
        print('\n\n{}'.format(100*'-'))
        print(f'Test {n} of {len(strings)}')
        print(f'Input: {string}')
        print(100*'-')

        # Get settings
        settings = get_setting(string, lx, ly, lz, cx, cy, cz,
                               r0, rxc, ryc, rzc, a)

        # Print results
        print('{:<15} {:<40} {:<15}'.format('Setting', 'Value', 'Type'))
        print(70*'-')
        for key, value in settings.items():
            print('{:<15} {:<40} {:<15}'.format(key, str(value), type(value).__name__))