"""
The namelist module deals with the namelists (.namel files) of the 1D model:
- search of a namelist (user directory, then package)
- phyex1d-namel_list and phyex1d-namel_show command line tools
"""

import argparse
import glob
import os
import sys
import textwrap

import f90nml

from . import user_dir
from . import commands_help

# Directory of the namelists provided with the package
PACKAGE_NAMELIST_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'namelists')


def namelist_files(name):
    """
    Files defining a namelist
    :param name: namelist name
    :return: (user file, package file), each being None if the file does not exist; the user
             file, if any, is the one used (it overrides the package file)
    """
    return tuple(os.path.join(namel_dir, name + '.namel')
                 if os.path.exists(os.path.join(namel_dir, name + '.namel')) else None
                 for namel_dir in (user_dir('namelists'), PACKAGE_NAMELIST_DIR))


def find_namelist(name):
    """
    File of a namelist
    :param name: namelist name or file name (with the .namel extension)
    :return: the file name (None if not found)
    """
    if name.endswith('.namel') and os.path.exists(name):
        return name
    return next((filename for filename in namelist_files(name) if filename is not None), None)


def list_namelists():
    """
    List of the available namelists (in the user directory and in the package)
    :return: list of (name, location, readable) tuples, sorted by name; location is 'internal'
             for a namelist of the package, the file name for a namelist of the user
             directory and 'internal overridden by <file name>' for a namelist of the
             package replaced by a namelist of the user directory; readable is False if the
             namelist file cannot be read
    """
    names = sorted(set(os.path.basename(filename)[:-len('.namel')]
                       for namel_dir in (user_dir('namelists'), PACKAGE_NAMELIST_DIR)
                       for filename in glob.glob(os.path.join(namel_dir, '*.namel'))))
    result = []
    for name in names:
        user_file, package_file = namelist_files(name)
        if user_file is None:
            location = 'internal'
        elif package_file is None:
            location = user_file
        else:
            location = 'internal overridden by ' + user_file
        try:
            with open(find_namelist(name), 'r', encoding='UTF-8') as f:
                f90nml.read(f)
            readable = True
        except (ValueError, IndexError, KeyError, TypeError, OSError, StopIteration):
            readable = False
        result.append((name, location, readable))
    return result


def main_namel_list():
    """Entry point of the phyex1d-namel_list command"""
    parser = argparse.ArgumentParser(
        description=textwrap.fill(
            'Lists the available namelists (name and location). Namelists are searched in '
            f'{user_dir("namelists")}, then in the package; a namelist of the package can be '
            'overridden by a file with the same name in the user directory. The namelist '
            'name can be given to phyex1d-exp_run (namel key of the PHYEX physics classes).'),
        epilog=commands_help(), formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.parse_args()
    namelists = list_namelists()
    width = max([len('name')] + [len(name) for name, _, _ in namelists])
    print(f'{"name":{width}s}  location')
    for name, location, readable in namelists:
        print(f'{name:{width}s}  {location}' + ('' if readable else ' (unreadable)'))


def main_namel_show():
    """Entry point of the phyex1d-namel_show command"""
    parser = argparse.ArgumentParser(
        description=textwrap.fill(
            'Prints the content of a namelist (.namel file). The output can be used as a '
            f'starting point to define a new namelist in {user_dir("namelists")}.'),
        epilog=commands_help(), formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('NAMELIST', help='namelist name (see phyex1d-namel_list)')
    args = parser.parse_args()
    filename = find_namelist(args.NAMELIST)
    if filename is None:
        sys.exit(f'Error: namelist {args.NAMELIST} not found (see phyex1d-namel_list)')
    with open(filename, 'r', encoding='UTF-8') as f:
        sys.stdout.write(f.read())
