# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller spec for the Graded Multilayer Reflectivity GUI.

Build the standalone executable with (from the project root)::

    pyinstaller packaging/gradmultilayer.spec

This produces ``dist/GradMultilayer.exe`` (a one-file GUI executable), which is
then bundled into the Windows installer by ``packaging/installer.iss``.
"""

import os

from PyInstaller.utils.hooks import collect_all, collect_data_files, collect_submodules

# The spec lives in packaging/; the project root is one level up.
PROJECT_ROOT = os.path.abspath(os.path.join(SPECPATH, ".."))

datas = []
binaries = []
hiddenimports = []

# matplotlib: data (mpl-data) and the Qt backend; collect only the backends
# (not matplotlib.tests, whose data is not installed).
datas += collect_data_files("matplotlib")
hiddenimports += collect_submodules("matplotlib.backends")

# xraydb: its SQLite optical-constant database and submodules.
d, b, h = collect_all("xraydb")
datas += d
binaries += b
hiddenimports += h

# scipy imports its compiled submodules lazily; make sure the ones the engine
# uses are pulled in.
hiddenimports += [
    "scipy.integrate._quadpack",
    "scipy.integrate._odepack",
    "scipy.optimize._zeros_py",
    "scipy.optimize._minpack",
]

a = Analysis(
    [os.path.join(PROJECT_ROOT, "run.py")],
    pathex=[PROJECT_ROOT],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["tkinter", "IPython", "pytest"],
    noarchive=False,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name="GradMultilayer",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=False,          # GUI application, no console window
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)
