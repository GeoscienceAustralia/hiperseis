#!/usr/bin/env python3
"""Build and test the ellip-corr Python interface with the running Python."""

import argparse
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=root / 'ellip-corr',
                        help='ellip-corr checkout (defaults to the submodule)')
    args = parser.parse_args()
    source = args.source.resolve()
    current = source / 'ellip' / 'pyellip.f'
    legacy = source / 'ellip' / 'ellipcorr.f'
    table = source / 'ellip' / 'elcordir.tbl'
    tests = source / 'tests' / 'test_ellipticity_corr.py'
    if not (table.is_file() and tests.is_file() and
            (current.is_file() or legacy.is_file())):
        parser.error('Incomplete ellip-corr checkout. Run git submodule update '
                     '--init -- ellip-corr from the HiPerSeis root.')

    modern = current.is_file()
    name = 'pyellip' if modern else 'ellipcorr'
    src = current if modern else legacy
    out = root / 'build' / name / sys.implementation.cache_tag
    target = out / 'ellip' / table.name
    if len(os.fsencode(target)) > 255:
        parser.error('The Fortran table path exceeds 255 bytes. Use a shorter checkout path.')
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(str(table), str(target))
    if modern:
        # F2PY encodes str as ASCII. Pass the filesystem bytes to Fortran
        # in the build copy only, so non-ASCII checkout paths also work.
        wrapper = source / 'PyEllipCorr.py'
        code = wrapper.read_text(encoding='utf-8')
        code = code.replace('coeffs(self._tbl_fn, ip)',
                            'coeffs(os.fsencode(self._tbl_fn), ip)')
        (out / wrapper.name).write_text(code, encoding='utf-8')

    subprocess.check_call([sys.executable, '-m', 'numpy.f2py', '-c',
                           str(src), '-m', name], cwd=str(out))
    env = os.environ.copy()
    env['PYTHONPATH'] = str(out)
    if not modern:
        env['ELLIPCORR'] = str(out)
    subprocess.check_call([sys.executable, '-m', 'pytest', '-q', str(tests)],
                          cwd=str(out), env=env)
    print('To use the tested extension in this shell, run')
    print('export PYTHONPATH=' + shlex.quote(str(out)) + '${PYTHONPATH:+:$PYTHONPATH}')
    if not modern:
        print('export ELLIPCORR=' + shlex.quote(str(out)))


if __name__ == '__main__':
    main()
