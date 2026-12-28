# Build with: pyinstaller scripts/line_node_processor.spec
# Makes dist/LineNodeProcessor with two programs that share their files:
#   LineNodeProcessor.exe  the window
#   lnp.exe                the command line
import os

from PyInstaller.utils.hooks import collect_data_files, collect_submodules

root = os.path.dirname(SPECPATH)
icon = os.path.join(root, "line_node_processor", "icon.ico")
a = Analysis([os.path.join(root, "main.py")], pathex=[root], datas=[(icon, "line_node_processor")] + collect_data_files("pyogrio") + collect_data_files("rasterio"),
             hiddenimports=["line_node_processor.gui.app"] + collect_submodules("pyogrio", filter=lambda n: ".tests" not in n)
             + collect_submodules("rasterio", filter=lambda n: ".rio" not in n),
             excludes=["tkinter", "matplotlib", "pandas", "geopandas", "PIL", "IPython", "pytest", "openpyxl",
                       "PySide6.QtQml", "PySide6.QtQuick", "PySide6.QtNetwork", "PySide6.QtOpenGL"])
pyz = PYZ(a.pure)
common = dict(exclude_binaries=True, icon=icon, upx=False)
window = EXE(pyz, a.scripts, [], name="LineNodeProcessor", console=False, **common)
command = EXE(pyz, a.scripts, [], name="lnp", console=True, **common)
COLLECT(window, command, a.binaries, a.datas, name="LineNodeProcessor", upx=False)
