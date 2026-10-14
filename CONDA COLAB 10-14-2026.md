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
import subprocess

def run(cmd):
    print(f">>> {cmd}")
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        print(r.stderr[-3000:])
        raise RuntimeError(f"Gagal: {cmd}")

# 1) Semua paket utama lewat conda dalam SATU perintah (versi konsisten)
run("mamba install -q -y -c conda-forge "
    "ambertools openmm pdbfixer parmed mdtraj rdkit openbabel "
    "mdanalysis prolif seaborn py3dmol scipy pandas matplotlib")

# 2) Hanya yang tidak ada di conda-forge
run("pip install -q git+https://github.com/pablo-arantes/biopandas")

# 3) Cek hasilnya
run("python -c \"import openmm, parmed, pytraj, MDAnalysis, prolif, rdkit, mdtraj; "
    "print('OpenMM', openmm.__version__, '| semua paket OK')\"")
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
