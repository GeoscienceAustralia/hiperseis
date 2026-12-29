# Anaconda-based Setups

1. Setup scripts provided for Linux, OSX and Windows (conda_env_*.sh) are based on
[Anaconda3-2021.11](https://repo.anaconda.com/archive/).
Refer to Anaconda installation instructions [here](https://conda.io/projects/conda/en/latest/user-guide/install/index.html)

2. Launch setup shell script for your OS:

Note that the setup script for Windows is a whittled down version compared to the Linux and OSX versions. While most of the dependecies 
are covered, some that require code compilation are excluded, specifically to cater to institutional Windows machines with strict security controlls in place. ``conda_env_windows.sh`` should be launched from Git BASH -- refer to its installation instructions [here](https://gitforwindows.org/).

 Launch setup script, e.g. for Linux as follows:
 
 ``source hiperseis/setup_scripts/conda_env_linux.sh env_name || true``

 where, ``env_name`` is the name of the environment to be created (e.g. hiperseis_env) and
 `` || true`` ensures the shell terminal the command is run from does not terminate
 if errors are encountered.



3. Activate the newly created environment:

``conda activate env_name``

Note that the environment must be activated for each new terminal session from which HiPerSeis scripts are to be run. Alternatively, it can be added to the ``.bashrc`` file.

# GADI

1. The setup script for GADI is launched as:

``sh hiperseis/setup_scripts/setup_env_gadi.sh env_name``

where, ``env_name`` is the name of the environment to be created (e.g. hiperseis_env).

2. Activate the newly created environment:

``source env_name/bin/activate``

Note that the environment must be activated for each new terminal session from which HiPerSeis scripts are to be run. Alternatively, it can be added to the ``.bashrc`` file.


## Building the optional ak135 ellipticity correction

Use the submodule revision recorded by the checked-out HiPerSeis branch.
The old `master` setup refers to `ellip/ellipcorr.f` and exposes
`ellipcorr.ellipticity_corr`. The submodule on `develop` instead has
`ellip/pyellip.f` and a `PyEllipCorr` wrapper. Renaming the source file
does not restore the other interface.

From the HiPerSeis root, with Python, NumPy, pytest, a C compiler and
gfortran available (also Meson and Ninja for recent F2PY), run:

```bash
git submodule update --init -- ellip-corr
python setup_scripts/build_ellip_corr.py
```

The helper uses the active interpreter's F2PY, builds only the correction
under `build/` and runs the submodule's reference tests. It does not run
the old top-level packaging step or require a versioned `f2py3.6` command.
It copies the coefficient table to the build directory. Only the build copy
of the current wrapper passes its path to F2PY as filesystem bytes, so a
non-ASCII checkout path works. Keep the full table path within 255 bytes.

After the tests pass, run the printed export command in your shell.
For the current wrapper, the following should give about 0.1566 seconds:

```python
from PyEllipCorr import PyEllipCorr

# Phase, epicentral distance (degrees), depth (km), source colatitude
# (degrees) and azimuth from the source to the station (degrees).
print(PyEllipCorr().get_correction('P', 65, 124, 120, 39))
```

For an existing checkout of the old submodule, pass
`--source /path/to/old/ellip-corr` and use both printed exports.
This builds the legacy Python extension without installing unrelated
HiPerSeis packages such as `convert_logs`. It is not a general installer.

Check the angle convention when comparing versions. The fourth argument
of `PyEllipCorr.get_correction` is source **colatitude**. The Fortran code
in the legacy submodule pinned by `master` (463e898) computes 90 minus
its fourth argument internally, so pass source **latitude** there.
For the same source at 30 degrees south, the legacy call is
`ellipcorr.ellipticity_corr('P', 65, 124, -30, 39)`.
