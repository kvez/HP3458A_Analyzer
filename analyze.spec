# -*- mode: python ; coding: utf-8 -*-
"""
PyInstaller spec – HP 3458A Zajanalízis
Futtatás: pyinstaller analyze.spec
"""

import os
from PyInstaller.utils.hooks import collect_submodules, collect_data_files

block_cipher = None

_lpsd_dll = r'C:\Python313\Lib\site-packages\lpsd\ltpda_dft.dll'
_lpsd_binary = [(_lpsd_dll, 'lpsd')] if os.path.isfile(_lpsd_dll) else []

hidden_imports = (
    collect_submodules('matplotlib')
    + collect_submodules('scipy')
    + collect_submodules('pandas')
    + [
        'tkinter',
        'tkinter.filedialog',
        '_tkinter',
        'scipy.special._ufuncs',
        'scipy.ndimage._ni_label',
        'scipy.stats._stats',
        'scipy.stats._continuous_distns',
    ]
)

datas = (
    collect_data_files('matplotlib')
    + collect_data_files('scipy')
)

a = Analysis(
    ['analyze.py'],
    pathex=[],
    binaries=_lpsd_binary,
    datas=datas,
    hiddenimports=hidden_imports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=['IPython', 'jupyter', 'notebook', 'pytest', 'docutils'],
    win_no_prefer_redirects=False,
    win_private_assemblies=False,
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.zipfiles,
    a.datas,
    [],
    name='HP3458A_Analyzer',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,          # UPX tömörítés kikapcsolva – antivírus false-positive elkerülése
    console=True,       # konzol ablak: print_stats kimenete látható marad
    disable_windowed_traceback=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon=None,
)
