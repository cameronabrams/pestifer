# Author: Cameron F. Abrams <cfa22@drexel.edu>.
"""
Various utility functions for pestifer
"""
import logging
import os
import time
import sys

import pandas as pd
import numpy as np

from argparse import ArgumentParser
from functools import wraps
from pathlib import Path

logger = logging.getLogger(__name__)

_fntiminginfo = {}
def countTime(fn):
    """
    Decorator to measure the time taken by a function to execute.
    It logs the time taken and the average time per call, as well as the number of calls made to the function.
    
    Parameters
    ----------
    fn : callable
        The function to be decorated. It can be any callable object, such as a function or a method.
    
    Returns
    -------
    callable
        A wrapper function that measures the execution time of the original function.
    """
    @wraps(fn)
    def measure_time(*args, **kwargs):
        keyname = f'{fn.__module__}.{fn.__name__}'
        if hasattr(fn, '__self__'):#.__class__.__name__=='method':
            keyname = f'{fn.__module__}.{type(fn.__self__).__name__}.{fn.__name__}'
        if not keyname in _fntiminginfo:
            _fntiminginfo[keyname] = dict(ncalls=0, totaltime=0.0, avgtimepercall=0.0, calltimes=[])
        t1 = time.time()
        result = fn(*args, **kwargs)
        t2 = time.time()
        _fntiminginfo[keyname]['ncalls'] += 1
        _fntiminginfo[keyname]['totaltime'] += t2 - t1
        _fntiminginfo[keyname]['avgtimepercall'] = _fntiminginfo[keyname]['totaltime'] / _fntiminginfo[keyname]['ncalls']
        _fntiminginfo[keyname]['calltimes'].append(t2 - t1)
        logger.debug(f'{keyname}: {(t2-t1)*1000:.6f} ms; avg {_fntiminginfo[keyname]["avgtimepercall"]*1000:.6f} ms/call; {_fntiminginfo[keyname]["ncalls"]} calls')
        return result
    return measure_time

def hms(seconds: float) -> str:
    seconds = int(round(seconds))
    h, rem = divmod(seconds, 3600)
    m, s = divmod(rem, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"

def hmsf(seconds: float, precision: int = 3) -> str:
    """Return HH:MM:SS.sss with seconds as float (no 24h wrap)."""
    sign = "-" if seconds < 0 else ""
    sec = round(abs(float(seconds)), precision)  # round first to avoid carry bugs
    h = int(sec // 3600)
    sec -= h * 3600
    m = int(sec // 60)
    sec -= m * 60
    # width for seconds: 2 digits + '.' + precision
    return f"{sign}{h:02d}:{m:02d}:{sec:0{precision+3}.{precision}f}"

def running_under_pytest() -> bool:
    return "pytest" in sys.modules or "PYTEST_CURRENT_TEST" in os.environ

def cell_from_xsc(xsc: Path | str):
    """
    Reads a NAMD extended system configuration file and returns the box vectors and origin.
    
    Parameters
    ----------
    xsc : str
        The path to the NAMD extended system configuration file.

    Returns
    -------
    tuple
        A tuple containing the box vectors and origin, or (None, None) if the file is not found or invalid.
    """
    if xsc and os.path.exists(xsc):
        try:
            celldf = pd.read_csv(xsc, skiprows=2, header=None, sep=r'\s+', index_col=None)
        except (pd.errors.EmptyDataError, pd.errors.ParserError):
            # a truncated or header-only xsc is just another invalid input; report it the same
            # way as a cell-less one rather than raising a pandas exception through the caller
            return None, None
        col = 'step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z s_x s_y s_z s_u s_v s_w'.split()[:len(celldf.columns)]
        celldf.columns = col
        if len(celldf.columns) < 13:
            # a run with no periodic cell (e.g. a vacuum minimize) writes an origin-only xsc:
            # `step o_x o_y o_z`, 4 columns
            return None, None
        avec = np.array(celldf.loc[0, ['a_x', 'a_y', 'a_z']].to_list())
        bvec = np.array(celldf.loc[0, ['b_x', 'b_y', 'b_z']].to_list())
        cvec = np.array(celldf.loc[0, ['c_x', 'c_y', 'c_z']].to_list())
        box = np.array([avec, bvec, cvec])
        orig = np.array(celldf.loc[0, ['o_x', 'o_y', 'o_z']].to_list())
        return box, orig
    return None, None

def cell_to_xsc(box: np.ndarray, orig: np.ndarray, xsc: Path | str):
    """
    Writes the box vectors and origin to a NAMD extended system configuration file.
    
    Parameters
    ----------
    box : np.ndarray
        A 3x3 array representing the box vectors.
    orig : np.ndarray
        A 3-element array representing the origin of the box.
    xsc : str
        The path to the NAMD extended system configuration file to be written.
    """
    with open(xsc,'w') as f:
        f.write('# NAMD extended system configuration output filewritten by pestifer\n')
        f.write('#$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z\n')
        f.write(f'0 {" ".join([f"{_:.6f}" for _ in box.reshape((9,)).tolist()])} {" ".join([f"{_:.6f}" for _ in orig])}\n')

def is_periodic(xsc: Path | str):
    """
    Checks to see if the contents of the NAMD
    output xsc indicate that the current system is periodic 
    
    Parameters
    ----------
    xsc : str
        The path to the NAMD extended system configuration file.

    Returns
    -------
    bool
        True if the xsc file contains periodic box vectors, False otherwise.
    """
    if xsc and os.path.exists(xsc):
        with open(xsc,'r') as f:
            lines = f.read().split('\n')
        specline = lines[1]
        specfields = specline.split()
        reqdfieldlabels = 'a_x a_y a_z b_x b_y b_z c_x c_y c_z'.split()
        check = all([x in specfields for x in reqdfieldlabels])
        return check
    return False

# def special_update(dict1: dict, dict2: dict):
#     """
#     Update dict1 with values from dict2 in a "special" way so that
#     any list values are appended rather than overwritten

#     Parameters
#     ----------
#     dict1: dict
#         The dictionary to be updated.
#     dict2: dict
#         The dictionary with values to update dict1 with.

#     Returns
#     -------
#     dict
#         The updated dictionary dict1 with values from dict2 merged in.
#     """
#     for k, v in dict2.items():
#         ov = dict1.get(k, None)
#         if not ov:
#             dict1[k] = v
#         else:
#             if type(v) == list and type(ov) == list:
#                 for nv in v:
#                     if not nv in ov:
#                         ov.append(nv)
#             elif type(v) == dict and type(ov) == dict:
#                 ov.update(v)
#             else:
#                 dict1[k] = v  # overwrite
#     return dict1

def protect_str_arg(arg: str | None):
    """
    Encode a string as one whitespace-free command-line token for a pestifer Tcl script, which
    decodes it with ``PestiferUtil::deprotect_str_arg``.

    ``%`` becomes ``%25`` and each space ``%20``.  (Spaces used to become underscores, which the
    Tcl side turned back into spaces -- every underscore, so a selection naming, say,
    ``resname SB3_10`` arrived as ``resname SB3 10``.)

    Parameters
    ----------
    arg : str or None
        The string to be processed. If None, returns an empty string.
    
    Returns
    -------
    str
        The encoded string.
    """
    if arg is None or not isinstance(arg, str):
        return ''
    return arg.replace('%', '%25').replace(' ', '%20')

def reduce_intlist(L: list[int]) -> str:
    """
    Generate a "reduced-byte" representation of a list of integers by collapsing 
    runs of adjacent integers into 'i to j' format. Example:

    [1,2,3,4,5,7,8,9,10,12] -> '1 to 5 7 to 10 12'

    Every integer appears exactly once in the result, in input order.  (An earlier version
    dropped, duplicated or invented members -- ``[5,6,8]`` gave ``'5 6'`` and ``[1,3,4]`` gave
    ``'1 to 4'`` -- and its output is a VMD ``serial`` selection, so the wrong atoms were
    selected.)

    Parameters
    ----------
    L : list
        The list of integers to be processed.

    Returns
    -------
    str
        The reduced representation as a string.
    """
    if not L:
        return ''
    runs = [[L[0], L[0]]]
    for x in L[1:]:
        if x == runs[-1][1] + 1:
            runs[-1][1] = x
        else:
            runs.append([x, x])
    out = []
    for a, b in runs:
        if a == b:
            out.append(f'{a}')
        elif b == a + 1:
            out.append(f'{a} {b}')
        else:
            out.append(f'{a} to {b}')
    return ' '.join(out)

# def inspect_package_dir(dirname, key=' ', use_yaml_headers_as_keys=False):
#     """
#     Returns the dictionary of names:classes for classes
#     defined in the given package directory.
#     Optionally, if key is given a value, the function returns
#     two lists: the first comprises classes that do NOT have
#     the key in their names and the second comprises the classes
#     that DO.
    
#     Class names are used as keys in the dictionaries that are 
#     returned, unless use_yaml_headers_as_keys is True; in that
#     case, the string class attribute yaml_header (if the class
#     defines one) is used as the key.
    
#     Parameters
#     ----------
#     dirname : str
#         The directory containing the package modules to inspect.
#     key : str, optional
#         A string to filter class names. If provided, the function will return two dictionaries: one
#         with classes that do not contain the key in their names, and another with classes that do.
#         Default is a single space (' '), which means no filtering.
#     use_yaml_headers_as_keys : bool, optional
#         If True, the function will use the `yaml_header` attribute of the classes as keys in the returned dictionaries.
#         If False, the class names will be used as keys. Default is False.
        
#     Returns
#     -------
#     tuple
#         A tuple containing two dictionaries:

#         - The first dictionary contains class names (or `yaml_header` if `use_yaml_headers_as_keys` is True) as keys and the corresponding classes as values.
#         - The second dictionary contains class names (or `yaml_header` if `use_yaml_headers_as_keys` is True) as keys and the corresponding classes as values, filtered by the presence of the `key` string in their names.
#     """
#     modules=glob.glob(f'{dirname}/*.py')
#     packagename=os.path.split(dirname)[-1]
#     for om in modules:
#         if '__init__' in om:
#             modules.remove(om)
#             break
#     obj_classes,objlist_classes={},{}
#     for om in modules:
#         modname=os.path.splitext(os.path.basename(om))[0]
#         x,y=inspect_classes(f'pestifer.{packagename}.{modname}',key=key,use_yaml_headers_as_keys=use_yaml_headers_as_keys)
#         obj_classes.update(x)
#         objlist_classes.update(y)
#     return obj_classes,objlist_classes

# def inspect_classes(module,key=' ',use_yaml_headers_as_keys=False):
#     """
#     Returns the dictionary of names:classes for classes
#     defined in the given module

#     Parameters
#     ----------
#     module : str
#         The name of the module to inspect.
#     key : str, optional
#         A string to filter class names. If provided, the function will return two dictionaries: one
#         with classes that do not contain the key in their names, and another with classes that do.
#         Default is a single space (' '), which means no filtering.
#     use_yaml_headers_as_keys : bool, optional
#         If True, the function will use the `yaml_header` attribute of the classes as keys in the returned dictionaries.
#         If False, the class names will be used as keys. Default is False.

#     Returns
#     -------
#     tuple
#         A tuple containing two dictionaries:

#         - The first dictionary contains class names (or `yaml_header` if `use_yaml_headers_as_keys` is True) as keys and the corresponding classes as values.
#         - The second dictionary contains class names (or `yaml_header` if `use_yaml_headers_as_keys` is True) as keys and the corresponding classes as values, filtered by the presence of the `key` string in their names.
#     """
#     importlib.import_module(module)
#     if key!=' ':
#         nonkey_classes={}
#         for name,cls in inspect.getmembers(sys.modules[module], lambda x: inspect.isclass(x) and (x.__module__==module) and key not in x.__name__):
#             if use_yaml_headers_as_keys and hasattr(cls,'_yaml_header'):
#                 nkey=cls._yaml_header
#             else:
#                 nkey=name
#             nonkey_classes[nkey]=cls
#         key_classes={}
#         for name,cls in inspect.getmembers(sys.modules[module], lambda x: inspect.isclass(x) and (x.__module__==module) and key in x.__name__):
#             if use_yaml_headers_as_keys and hasattr(cls,'_yaml_header'):
#                 nkey=cls._yaml_header
#             else:
#                 nkey=name
#             key_classes[nkey]=cls
#         return nonkey_classes,key_classes
#     else:
#         classes={}
#         for name,cls in inspect.getmembers(sys.modules[module], lambda x: inspect.isclass(x) and (x.__module__==module)):
#             if use_yaml_headers_as_keys and hasattr(cls,'_yaml_header'):
#                 nkey=cls._yaml_header
#             else:
#                 nkey=name
#             classes[nkey]=cls
#         return classes,{}

def replace(data: list | dict, match: str, repl: str) -> None:
    """
    Recursive value search-and-replace; data is either list or dictionary; nesting is ok

    Parameters
    ----------
    data : dict or list
        The data structure in which to search and replace values.
    match : str
        The string to match in the data structure. If a value matches this string, it will be replaced.
    repl : str
        The string to replace the matched value with. If a value contains the match string, it will be replaced with this string.
    """
    match_str = r'$(' + match + r')'
    if isinstance(data, (dict, list)):
        for k, v in (data.items() if isinstance(data, dict) else enumerate(data)):
            if v == match_str:
                data[k] = repl
            elif type(v) == str and match_str in v:
                data[k] = data[k].replace(match_str, repl)
            replace(v, match, repl)

def flatten(current: dict, key: str, result: dict) -> dict:
    """
    Recursively flattens a nested dictionary into a single-level dictionary with keys as dot-separated paths.
    
    Parameters
    ----------
    current : dict
        The current dictionary to flatten.
    key : str
        The base key to prepend to the flattened keys.
    result : dict
        The dictionary to store the flattened key-value pairs.
    """
    if isinstance(current, dict):
        for k in current:
            new_key = "{0}.{1}".format(key, k) if len(key) > 0 else k
            flatten(current[k], new_key, result)
    else:
        result[key] = current
    return result

def write_residue_map(the_map: dict, filename: str) -> None:
    """
    Writes a flattened map of residue objects to a file.
    The map is flattened such that each key is a dot-separated string representing the path to the value,
    and the values are the attributes of the residue objects specified by ``valkeys``.
    
    Parameters
    ----------
    the_map : dict
        A dictionary where keys are strings of the form <chainID>:<resid> as labelled in a CIF file, and values are strings of the form <chainID>:<resid> as labelled by the "auth" attributes.
    filename : str
        The name of the file to which the flattened map will be written.
    valkeys : list of str, optional
        A list of attribute names to be extracted from the residue objects. Default is [``chainID``, ``resid``].
    """
    with open(filename, 'w') as f:
        for k, v in the_map.items():
            f.write(f'{k},{v}\n')

def tarball_walk(tar):
    """
    Simulates os.walk() for tarball contents. (chatgpt)

    Parameters
    ----------
    tar : tarfile.TarFile
        A tarfile object representing the tarball to walk through.

    Yields
    ------
    tuple
        A tuple containing the directory path, a list of subdirectories, and a list of files
        in the current directory.
    """
    # This will hold the current directory and all its subdirectories and files
    directories = {}

    # Get all members (files and directories)
    for member in tar.getmembers():
        # Split the member's name into parts, treating '/' as directory separator
        parts = member.name.split('/')
        
        # Reconstruct directory structure by iterating over parts
        for i in range(1, len(parts)):
            dir_path = '/'.join(parts[:i])  # Get the directory path
            if dir_path not in directories:
                directories[dir_path] = []

        # Store the file under its directory
        dir_path = '/'.join(parts[:-1])  # Get the directory of the current file
        if dir_path not in directories:
            directories[dir_path] = []
        directories[dir_path].append(parts[-1])  # Add the file itself

    # Now iterate over directories and their files, similar to os.walk
    for dir_path, files in directories.items():
        yield dir_path, [], files

def remove_argument(parser: ArgumentParser, name_or_flag: str):
    """Remove an argument by its dest name or option string."""
    target_action = None
    # Look through all actions
    for action in parser._actions:
        if action.dest == name_or_flag or name_or_flag in action.option_strings:
            target_action = action
            break
    if target_action is None:
        raise ValueError(f"Argument {name_or_flag} not found")

    # Remove from master list
    parser._actions.remove(target_action)

    # Remove from all groups (positional, optional, custom)
    for group in parser._action_groups:
        if target_action in group._group_actions:
            group._group_actions.remove(target_action)

    # If it was optional, also clear option string mappings
    for opt in getattr(target_action, "option_strings", []):
        parser._option_string_actions.pop(opt, None)

def symmetry_str(value) -> str:
    """
    Normalize a crystallographic symmetry operator to the PDB string form.

    pidibble's mmCIF parser rectifies symmetry operators (e.g. ``1_555``) to a
    numeric value (``1555.0``); its PDB parser yields the string ``'1555'``. This
    coerces either representation to the PDB string form so SSBOND/LINK symmetry
    values are consistent regardless of input format.
    """
    if isinstance(value, float):
        return str(int(value))
    if isinstance(value, int):
        return str(value)
    return '' if value is None else str(value)


def strip_cif_category(filepath, category='pdbx_audit_revision_item'):
    """
    Remove an mmCIF category from a .cif file, in place, with a dependency-free text
    edit (no mmcif/pdbx library needed).

    VMD's pdbx plugin mis-parses some RCSB mmCIF files that carry a
    ``pdbx_audit_revision_item`` loop — it reports "coordinate fields not found" and
    reads only the audit rows as atoms. pestifer therefore strips that category before
    handing the .cif to VMD. Handles both the ``loop_`` and single-row category forms.
    """
    from pathlib import Path
    prefix = f'_{category}.'
    src = Path(filepath).read_text().splitlines(keepends=True)
    out = []
    i, n = 0, len(src)
    while i < n:
        stripped = src[i].strip()
        if stripped == 'loop_':
            # collect the loop header lines that immediately follow
            j = i + 1
            while j < n and src[j].lstrip().startswith('_'):
                j += 1
            headers = [src[h].strip() for h in range(i + 1, j)]
            if headers and all(h.startswith(prefix) for h in headers):
                # drop `loop_`, its headers, and the data rows up to the next block
                # terminator (`#`, another `loop_`, a `data_` block, or a new category)
                k = j
                while k < n:
                    s = src[k].strip()
                    if s == '#' or s == 'loop_' or s.startswith('data_') or s.startswith('_'):
                        break
                    k += 1
                i = k
                continue
        elif stripped.startswith(prefix):
            # single-row form: `_category.attr  value`
            i += 1
            continue
        out.append(src[i])
        i += 1
    Path(filepath).write_text(''.join(out))
