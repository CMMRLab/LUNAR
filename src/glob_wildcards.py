# -*- coding: utf-8 -*-
"""
@author: Josh Kemppainen
Revision 1.0
February 18, 2025
Michigan Technological University
1400 Townsend Dr.
Houghton, MI 49931
"""
##############################
# Import Necessary Libraries #
##############################
import math
import fnmatch
import re
import os


# Function to convert string to float or int and will default to string if needed
def string2digit(string):
    try:
        if re.fullmatch(r'[+-]?[0-9]+', string): return int(string)
        digit = float(string)
        if digit.is_integer(): return int(digit)
        if not math.isfinite(digit): return string
        return digit
    except (ValueError, TypeError, OverflowError):
        return string


# Function to get a value bound between two characters in a string. Example:
#    value = get_value_between_characters("example[EXTRACT-ME]example")
#    value = EXTRACT-ME
def get_value_between_characters(string, start_char="[", end_char="]"):
    start_index = string.find(start_char)
    if start_index == -1:
        return None

    end_index = string.find(end_char, start_index + 1)
    if end_index == -1:
        return None
    return string2digit(string[start_index + 1:end_index])

    
# A bracket expression such as [0-9], [!a] or []] matches one character.
# An unmatched opening bracket is a literal character.
glob_token = re.compile(r'\[(?:!|(?!\!)).[^\]]*\]|\*+|.', re.DOTALL)


# Return one value per uninterrupted group of wildcard characters.
# Example: run_*/temp_???K_time_*ps.log -> [1, 300, 10]
def get_glob_wildcards(glob_string, matched_string):
    # Match one directory or filename at a time, as in glob.glob(recursive=False).
    def split_path(path):
        path = os.fspath(path)
        if os.altsep: path = path.replace(os.altsep, os.sep)
        return [part for part in path.split(os.sep) if part not in ('', '.')]

    patterns = split_path(glob_string)
    names = split_path(matched_string)
    if len(patterns) != len(names): return []

    wildcards = []
    for pattern, name in zip(patterns, names):
        if not fnmatch.fnmatch(name, pattern): return []
        start = None
        index = 0
        for match in glob_token.finditer(pattern):
            token = match.group()
            if token[0] in '*?' or len(token) > 1:
                if start is None: start = index
                if token[0] == '*':
                    # Use the shortest match that allows the remaining pattern to fit.
                    remainder = pattern[match.end():]
                    if not remainder: index = len(name)
                    while index <= len(name) and not fnmatch.fnmatch(name[index:], remainder):
                        index += 1
                    if index > len(name): return []
                else:
                    index += 1
            else:
                # Keep empty matches so subsequent wildcard indices stay aligned.
                if start is not None:
                    wildcards.append(string2digit(name[start:index]))
                    start = None
                index += 1
        if start is not None:
            wildcards.append(string2digit(name[start:index]))
    return wildcards


# Select the wildcard with the highest percentage of digits. First wins ties.
def get_numeric_wildcard(wildcards):
    numeric = None
    best = 0
    for wildcard in wildcards or []:
        string = str(wildcard)
        if not string: continue
        digits = ''.join(i for i in string if i.isdecimal())
        fraction = len(digits)/len(string)
        if fraction <= best: continue
        best = fraction

        if isinstance(wildcard, (int, float)):
            numeric = wildcard
            continue

        # Preserve signs, decimal points and exponents for single numbers.
        # Keep the original digit concatenation for labels with multiple numbers.
        numbers = re.findall(r'(?:(?<![a-zA-Z0-9])[+-])?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?', string)
        if len(numbers) == 1:
            numeric = string2digit(numbers[0])
        else:
            numeric = string2digit(digits)
    return numeric


if __name__ == '__main__':
    tests = [
        ('run1/time_*ps.log.lunar', 'run1/time_1ps.log.lunar', [1]),
        ('run_*/temp_*K_time_*ps.log', 'run_2/temp_300K_time_0ps.log', [2, 300, 0]),
        ('*_time_*', '300K_time_10ps', ['300K', '10ps']),
        ('time_*_*', 'time_1_1', [1, 1]),
        ('time_*_*', 'time__2', ['', 2]),
        ('*.log', 'test.log.log', ['test.log']),
        ('???.[mp][od][lb]*', '300.mol', [300, 'mol']),
        ('[!a]_*', 'a_1', []),
        ('[0-9]_*', '3_1', [3, 1]),
        ('*_*', 'a_b_c', ['a', 'b_c']),
        ('*.log', 'run/a.log', []),
        ('*.log', 'data.txt', []),
        ('*.log', '-1.5.log', [-1.5]),
        ('*.log', '1e-5.log', [1e-5])]
    for pattern, filename, expected in tests:
        result = get_glob_wildcards(pattern, filename)
        assert result == expected, (pattern, filename, result, expected)
    for values, expected in [([], None), (['', 'abc'], None), (['', 0], 0),
                             ([300, '10ps'], 300), (['300K', 10], 10),
                             ([-1.5], -1.5), (['1e-5ps'], 1e-5), ([1e-5], 1e-5)]:
        assert get_numeric_wildcard(values) == expected, values
    print('Wildcard tests passed')
