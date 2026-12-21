# -*- coding: utf-8 -*-
"""
@author: Josh Kemppainen
Revision 1.0
December 21, 2026
Michigan Technological University
1400 Townsend Dr.
Houghton, MI 49931
"""
##############################
# Import Necessary Libraries #
##############################
import math
import ast



##############################################################
# Function to convert a string to an int, float, list, tuple, #
# Boolean, or None. Return original string if parsing fails.  #
##############################################################
def parse_setting(value, variables=None):
    if variables is None: variables = {}

    # Function to convert individual nodes
    def convert(node):

        # Handle lists
        if isinstance(node, ast.List):
            return [convert(i) for i in node.elts]

        # Handle tuples and comma-separated values
        if isinstance(node, ast.Tuple):
            return tuple(convert(i) for i in node.elts)

        # Handle internally computed variables and mathematical constants
        if isinstance(node, ast.Name):
            if node.id in variables: return variables[node.id]
            if node.id == 'pi': return math.pi
            if node.id == 'e': return math.e

        # Handle positive and negative signs
        if isinstance(node, ast.UnaryOp):
            a = convert(node.operand)
            if type(a) in (int, float):
                if isinstance(node.op, ast.USub): return -a
                if isinstance(node.op, ast.UAdd): return a
            raise ValueError

        # Handle mathematical operations
        if isinstance(node, ast.BinOp):
            a = convert(node.left)
            b = convert(node.right)
            if type(a) in (int, float) and type(b) in (int, float):
                if isinstance(node.op, ast.Add):  return a+b
                if isinstance(node.op, ast.Sub):  return a-b
                if isinstance(node.op, ast.Mult): return a*b
                if isinstance(node.op, ast.Div):  return a/b
            raise ValueError

        # Handle integers, floats, strings, Booleans and None
        item = ast.literal_eval(node)
        if type(item) in (int, float, str, bool) or item is None:
            return item
        raise ValueError

    # Attempt to convert string
    value = value.strip()
    try:
        node = ast.parse(value, mode='eval').body
        return convert(node)
    except (SyntaxError, ValueError, TypeError, ArithmeticError, RecursionError):
        return value
    
    
# Function to parse misc string into dict of settings
def get_misc_setting(setting_string, variables=None):

    # Parse misc string
    setting = {} # {keyword:float, int, Boolean, list, tuple, or string}
    tmp1 = setting_string.split(';')
    for tmp2 in tmp1:
        tmp3 = tmp2.split('=', 1)
        if len(tmp3) == 2:
            i = tmp3[0].strip()
            j = parse_setting(tmp3[1], variables)
            setting[i] = j
    return setting


if __name__ == '__main__':

    # Define test settings
    setting_string = (
        "integer=10; "
        "float=1.25; "
        "scientific=1e-5; "
        "fraction=1/2; "
        "negative=-3/4; "
        "list=[1, 2, 3]; "
        "tuple=(1, 2, 3); "
        "comma=1, 2, 3; "
        "mixed=[1, 2.5, 1e-5, 1/4]; "
        "nested=[[1, 2], [3, 4]]; "
        "boolean=True; "
        "none=None; "
        "constant=pi/2; "
        "string=linear; "
        "invalid=1/0; "
        "unsupported=max(1, 2)"
    )
    
    print(setting_string)
    settings = get_misc_setting(setting_string)
    for key, value in settings.items():
        print('{:<20} = {}'.format( key, str(value)) )