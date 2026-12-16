"""
Safety and sanity check for kinetic EFIT k-files, independent of the IDL code.

A k-file PASSES only if:
  1. every MDSOUT assignment in the file is 0 (raw text scan, all occurrences),
     and the value EFIT will actually use (last one in IN1, as parsed) is 0;
  2. no quoted string in IN1 contains namelist text ('=' or a line break),
     which is what happened when edit_kfile inserted the kinetic settings
     inside TABLE_DIR="...";
  3. the kinetic pressure constraint is really there: KPRFIT>0, NPRESS>0 and
     PRESSR / RPRESS / SIGPRE each have NPRESS values.
It also prints the settings that matter for the kinetic fit.

Usage:  kefit-check-kfile work/<shot>/kfiles/qx*      (exit code 1 on any failure)
"""
import re
import sys
import io
import f90nml


def namelist_block(text, name):
    """Return the text of namelist &NAME ... / , finding the terminating '/'
    outside of quoted strings (both ' and " quotes)."""
    start = re.search(r'[&$]' + name + r'\b', text, flags=re.IGNORECASE)
    if start is None:
        return None
    quote = ''
    for i in range(start.end(), len(text)):
        c = text[i]
        if quote:
            if c == quote:
                quote = ''
        elif c in ('"', "'"):
            quote = c
        elif c == '/':
            return text[start.start():i + 1]
        elif text[i:i + 4].upper() in ('$END', '&END'):
            return text[start.start():i + 4]
    return None


def quoted_strings(block):
    """All quoted strings in a namelist block (handles both quote types)."""
    return re.findall(r'"[^"]*"|\'[^\']*\'', block)


def check(path, require_kinetic=True, require_offline=False):
    """require_kinetic: check 3 (pressure constraint) - False for magnetics-only k-files.
    require_offline: also require MDSGREEN=0 (Green tables from files, no MDS+ needed)."""
    text = open(path).read()
    problems = []

    # 1a. raw scan: every MDSOUT anywhere in the file (including inside strings)
    raw_mdsout = re.findall(r'MDSOUT\s*=\s*(-?\d+)', text, flags=re.IGNORECASE)
    if not raw_mdsout:
        problems.append('no MDSOUT assignment found (EFIT default is 0, but be explicit)')
    if any(int(v) != 0 for v in raw_mdsout):
        problems.append(f'MDSOUT values found in file: {raw_mdsout} (all must be 0)')

    block = namelist_block(text, 'IN1')
    if block is None:
        problems.append('could not find the end of the IN1 namelist')
        return problems, {}

    # 2. no namelist text inside strings
    for s in quoted_strings(block):
        if '=' in s or '\n' in s:
            problems.append(f'quoted string contains namelist text: {s[:60]!r}...')

    # parse IN1 independently with f90nml (repeated variables: f90nml keeps the
    # last assignment, the same as gfortran, which we tested)
    parser = f90nml.Parser()
    try:
        nml = parser.read(io.StringIO(block + '\n'))['in1']
    except Exception as err:
        problems.append(f'f90nml could not parse IN1: {err}')
        return problems, {}

    as_list = lambda v: v if isinstance(v, list) else [v]
    # 1b. effective MDSOUT
    if nml.get('mdsout', 0) != 0:
        problems.append(f"effective MDSOUT = {nml.get('mdsout')}")

    if require_offline and nml.get('mdsgreen', 1) != 0:
        problems.append(f"MDSGREEN = {nml.get('mdsgreen')} (offline run needs MDSGREEN=0)")

    # 3. kinetic constraint present and consistent
    npress = nml.get('npress', 0) if require_kinetic else 0
    if require_kinetic and nml.get('kprfit', 0) <= 0:
        problems.append('KPRFIT is not > 0: pressure is not being fitted')
    if require_kinetic and not npress:
        problems.append('NPRESS missing or 0')
    for key in ['pressr', 'rpress', 'sigpre']:
        n = len(as_list(nml.get(key, [])))
        if npress and n < npress:
            problems.append(f'{key.upper()} has {n} values, NPRESS={npress}')

    summary = {k.upper(): nml.get(k) for k in
               ['ishot', 'itime', 'mdsout', 'mdsgreen', 'keqdsk', 'mds_tree', 'kprfit', 'kppfnc',
                'kppknt', 'kppcur', 'pptens', 'kfffnc', 'kffcur', 'npress', 'kbetapr',
                'fwtqa', 'fwtcur']}
    if nml.get('kppknt'):
        summary['PPKNT'] = as_list(nml.get('ppknt'))[:nml['kppknt']]
    if npress:
        summary['RPRESS'] = as_list(nml['rpress'])[:npress]
        summary['PRESSR'] = as_list(nml['pressr'])[:npress]
        summary['SIGPRE'] = as_list(nml['sigpre'])[:npress]
    summary['raw MDSOUT occurrences'] = raw_mdsout
    return problems, summary


def main(paths):
    n_fail = 0
    for path in paths:
        problems, summary = check(path)
        status = 'PASS' if not problems else 'FAIL'
        print(f'\n[{status}] {path}')
        for k, v in summary.items():
            if isinstance(v, list) and v and isinstance(v[0], float):
                v = '[' + ', '.join(f'{x:.4g}' for x in v) + ']'
            print(f'    {k:24s} {v}')
        for p in problems:
            print(f'  !! {p}')
        n_fail += bool(problems)
    print(f'\n{len(paths) - n_fail} passed, {n_fail} failed')
    return 1 if n_fail else 0


def cli():
    """Console entry point (kefit-check-kfile)."""
    if len(sys.argv) < 2 or sys.argv[1] in ('-h', '--help'):
        print(__doc__)
        sys.exit(0)
    sys.exit(main(sys.argv[1:]))


if __name__ == '__main__':
    cli()
