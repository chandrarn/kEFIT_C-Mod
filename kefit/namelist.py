"""Reading and editing EFIT k-file namelists.

Edits are always APPENDED as extra 'NAME= value' lines at the end of a namelist: with
gfortran the last value of a repeated variable wins (tested), so the
original text is never altered and the change is easy to see in the file.
"""
import re
import f90nml

from .checker import namelist_block, check   # quote-aware '/' search; safety checker

__all__ = ['namelist_block', 'check', 'read_namelist', 'add_entries', 'fmt']


def read_namelist(text, name):
    """Effective values of namelist `name` (e.g. 'IN1', 'INWANT', 'EDAT') as a dict.
    '$NAME ... $END' blocks are converted to '&NAME ... /' first."""
    block = namelist_block(text, name)
    if block is None:
        raise KeyError(f'namelist {name} not found')
    block = re.sub(r'^\s*[$&](\w+)', r'&\1', block.strip())
    block = re.sub(r'[$&]END\s*$', '/', block, flags=re.IGNORECASE)
    return f90nml.reads(block)[name.lower()]


def add_entries(path, name, entries):
    """Append 'KEY= value' lines at the end of namelist `name` in file `path`."""
    text = open(path).read()
    block = namelist_block(text, name)
    if block is None:
        raise KeyError(f'namelist {name} not found in {path}')
    end = text.index(block) + len(block) - 1
    if text[end] != '/':
        raise ValueError(f'namelist {name} in {path} does not end with "/"')
    new = ''.join(f' {k}= {v}\n' for k, v in entries.items())
    with open(path, 'w') as fh:
        fh.write(text[:end] + new + text[end:])


def fmt(values):
    """Comma-separated namelist array."""
    return ', '.join(f'{v:.6g}' for v in values)
