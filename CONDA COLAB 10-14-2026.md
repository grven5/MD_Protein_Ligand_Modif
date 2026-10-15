Pada 10/14/2026 terjadi perubahan enviroment google colab sehingga instalisasi conda colab 
Notebook mengalami ketidakcocokan antara environment Python, CondaColab, Pixi, dan dependensi yang dibutuhkan untuk simulasi protein–ligan.

Instalisasi conda colab dari ipynb original ganti kode "Install conda colab" dengan kode berikut:

```r
#@title **Install Conda Colab**
#@markdown It will restart the kernel (session), don't worry.

!pip install -q condacolab
import condacolab
condacolab.install()
```

Bila tertulis "✨🍰✨ Everything looks OK!" lanjutkan "Install dependencies"
1. Ganti "Install Dependencies" lalu jalankan kode berikut: 

```r
#@title **Install dependencies**
#@markdown It will take a few minutes, please, drink a coffee and wait. ;-)
import subprocess, shutil, glob, sys

def run(cmd, must=True):
    print(f">>> {cmd}")
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        print("STDOUT:", r.stdout[-2500:])
        print("STDERR:", r.stderr[-3500:])
        if must:
            raise RuntimeError(f"Gagal: {cmd}")
    return r.returncode == 0

# Cari mamba (PATH dulu, lalu lokasi umum condacolab)
cands = [shutil.which("mamba")] + glob.glob("/content/.pixi/envs/*/bin/mamba") \
        + glob.glob("/opt/conda/bin/mamba") + glob.glob("/usr/local/bin/mamba")
MAMBA = next((c for c in cands if c), None)
print("Kernel python:", sys.executable)
print("mamba:", MAMBA)
assert MAMBA, "mamba tidak ditemukan: pastikan condacolab.install() sudah selesai dan kernel sudah restart"

# 1) Semua paket lewat conda, satu perintah (tanpa pip uninstall, tanpa force-reinstall)
run(f"{MAMBA} install -q -y -c conda-forge "
    "numpy scipy pandas matplotlib seaborn "
    "ambertools openmm pdbfixer parmed mdtraj "
    "rdkit mdanalysis prolif py3dmol")

# 2) biopandas: --no-deps supaya pip tidak menyentuh numpy/pandas
run("pip install -q --no-deps looseversion")
run("pip install -q --no-deps git+https://github.com/pablo-arantes/biopandas")

# 3) Cek di proses Python baru
check = (
    "import numpy, scipy, pandas, matplotlib, seaborn, openmm, pdbfixer, parmed, "
    "mdtraj, pytraj, MDAnalysis, rdkit, prolif, py3Dmol; "
    "from biopandas.pdb import PandasPdb; "
    "print('numpy', numpy.__version__, '| OpenMM', openmm.__version__, '| SEMUA OK')"
)
run(f'python -c "{check}"')
print("\nSelesai. Instalisasi Dependencies Berhasil.")
```
2. Selanjutnya jalankan kode "Load Dependencies" :
```r
#@title **Load dependencies**
from openmm import app, unit
from openmm.app import HBonds, NoCutoff, PDBFile
import parmed as pmd
from biopandas.pdb import PandasPdb
import openmm as mm
from openmm import *
from openmm.app import *
from openmm.unit import *
import os
import urllib.request
import numpy as np
import MDAnalysis as mda
import py3Dmol
import pytraj as pt
import platform
import scipy.cluster.hierarchy
from scipy.spatial.distance import squareform
import scipy.stats as stats
import matplotlib.pyplot as plt
import pandas as pd
from scipy.interpolate import griddata
import seaborn as sb
from statistics import mean, stdev
from pytraj import matrix
from matplotlib import colors
from matplotlib_inline.backend_inline import set_matplotlib_formats
```

Selanjutnya jalankan kode berikutnya yang telah terformat di ipynb original
