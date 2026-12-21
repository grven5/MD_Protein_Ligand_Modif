<h2 align="center"><img width="600" height="90" alt="image" src="https://github.com/user-attachments/assets/a69f269e-bdbf-4f88-a9fd-2c91de4b5e45" /></>
	
"Beyond Static Docking. Into Protein-Ligand Dynamics"
</h2>
<div align="center">
<a href="https://colab.research.google.com/github/pablo-arantes/making-it-rain/blob/main/Protein_ligand.ipynb#scrollTo=LXyL26HCO8Bu">
  <img src="https://img.shields.io/badge/Open%20in%20Colab-F9AB00?logo=googlecolab&logoColor=white&style=for-the-badge" alt="OPENMM: Protein-Ligand"/></a>
<a href="https://github.com/grven5/MD_Protein_Ligand_Modif/blob/main/LICENSE">
  <img src="https://img.shields.io/badge/License-MIT-yellow.svg?style=for-the-badge" alt="License: MIT"/></a>
<a href="https://openmm.org/">
  <img src="https://img.shields.io/badge/OpenMM-MD%20Engine-007ec6?logo=data:image/svg%2Bxml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCAxMzAgMTIwIj48cGF0aCBkPSJNODMuMyAzMS43QTQwIDQwIDAgMSAwIDgzLjMgODguMyIgZmlsbD0ibm9uZSIgc3Ryb2tlPSIjZmZmIiBzdHJva2Utd2lkdGg9IjE4IiBzdHJva2UtbGluZWNhcD0icm91bmQiLz48cG9seWdvbiBwb2ludHM9IjEwNiw2MCA5OSw3Mi4xIDg1LDcyLjEgNzgsNjAgODUsNDcuOSA5OSw0Ny45IiBmaWxsPSJub25lIiBzdHJva2U9IiNmYmJmMjQiIHN0cm9rZS13aWR0aD0iOSIgc3Ryb2tlLWxpbmVqb2luPSJyb3VuZCIvPjxsaW5lIHgxPSIxMDYiIHkxPSI2MCIgeDI9IjExOSIgeTI9IjYwIiBzdHJva2U9IiNmYmJmMjQiIHN0cm9rZS13aWR0aD0iOSIgc3Ryb2tlLWxpbmVjYXA9InJvdW5kIi8%2BPC9zdmc%2B&labelColor=555&style=for-the-badge" alt="OpenMM"/></a>
<a href="https://github.com/pablo-arantes/making-it-rain">
  <img src="https://img.shields.io/badge/Making--it--rain-Original%20Repo-007ec6?logo=github&logoColor=white&labelColor=555&style=for-the-badge" alt="Making-it-rain"/></a>
</div>

<h3/>
📄 LATAR BELAKANG
</h3>

1. Kode ini merupakan modifikasi dari Protein–Ligand Molecular Dynamics Notebook (Arantes et al., 2021), lihat: <a href="https://colab.research.google.com/github/pablo-arantes/making-it-rain/blob/main/Protein_ligand.ipynb#scrollTo=LXyL26HCO8Bu">
    <img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open in Colab"/></a></div>
2. kode program tersebut sering kali tidak bisa dijalankan karena perubahan enviroment colab, sehingga kami memodifikasi kode agar bisa menjalankan simulasi secara update.
3. Kode enviroment colab yang disediakan oleh Arantes et al (2021) tidak menyediakan fitur jeda untuk simulasi, bahkan permasalahan diskoneksi runtime mengakibatkan penggunaan simulasi untuk waktu panjang menjadi terbatas. Kami menambahkan fitur jeda saat melakukan equilibrasi dan produksi MD dalam mengatasi masalah ini
4. Kode ini ekonomis bagi peneliti bioinformatika dengan keterbatasan device. Cukup membuat banyak akun google dalam menjalankan simulasi tak terbatas, dan anda bisa membuat jeda kapan pun dalam equilibrasi dan produksi 


### 🧬 INSTALISASI ENVIROMENT DINAMIKA
---

#### 1. Install Conda Colab
CondaColab dalam Molecular Dynamics (MD) adalah alat bantu untuk memasang dan menjalankan lingkungan Conda di Google Colab, sehingga kita bisa menggunakan perangkat lunak simulasi molekuler yang membutuhkan pustaka atau dependensi tertentu.
```r
#@title **Install Conda Colab**
#@markdown It will restart the kernel (session), don't worry.

!pip install -q "https://github.com/conda-incubator/condacolab/archive/main.zip"
import condacolab
condacolab.install(python_version="3.12")
```
<h5 align="right">[Update: 12/17/2026]</h5>

#### 2. Menyiapkan dependencies
dependencies adalah paket perangkat lunak atau pustaka yang dibutuhkan agar program simulasi dan analisis dapat berjalan dengan benar.
<details>
  <summary>Instal dependencies - menginstal paket untuk MD</summary>
  
```r
#@title **Install dependencies**
#@markdown It will take a few minutes, please, drink a coffee and wait. ;-)
# install dependencies
import subprocess
import sys
subprocess.run("pip install numpy==1.26.4", shell=True)
import numpy as np
print(np.__version__)
subprocess.run("pixi add ambertools", shell=True)
# import pytraj as pt
subprocess.run("pip -q install py3Dmol", shell=True)
subprocess.run("pip install git+https://github.com/pablo-arantes/biopandas", shell=True)
subprocess.run("pixi add openmm", shell=True)
subprocess.run("pixi add pdbfixer", shell=True)
subprocess.run("pip install rdkit==2025.3.1", shell=True)
subprocess.run("pip install prolif==1.1.0", shell=True)
subprocess.run("pip install openbabel-wheel", shell=True)
subprocess.run("pixi add parmed", shell=True)
subprocess.run("pixi add mdtraj", shell=True)
subprocess.run("pip install MDAnalysis==2.8.0", shell=True)
subprocess.run("pip install seaborn", shell=True)

#load dependencies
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
from IPython.display import set_matplotlib_formats
```
</details>
<details>
  <summary>Load Dependencies - Memuat paket telah tersimpan</summary>
  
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
</details>

<h5 align="right">[12-17-2026: Tidak perlu load dependencies]</h5>

<b>Tabel 1</b>. Paket-Paket Dependencies
<table>
  <thead>
    <tr>
      <th width="60">No.</th>
      <th width="180">Nama Paket</th>
      <th width="700">Fungsi Utama</th>
    </tr>
  </thead>
  <tbody>
    <tr><td>1</td><td><code>ambertools</code></td><td>Preparasi sistem biomolekul, parameterisasi, dan analisis energi MD</td></tr>
    <tr><td>2</td><td><code>openmm</code></td><td>Menjalankan simulasi Molecular Dynamics</td></tr>
    <tr><td>3</td><td><code>pdbfixer</code></td><td>Memperbaiki struktur protein, termasuk residu atau atom yang hilang</td></tr>
    <tr><td>4</td><td><code>parmed</code></td><td>Mengelola dan mengonversi parameter serta topologi sistem biomolekul</td></tr>
    <tr><td>5</td><td><code>mdtraj</code></td><td>Analisis trajektori MD, RMSD, RMSF, dan jarak atom</td></tr>
    <tr><td>6</td><td><code>rdkit</code></td><td>Manipulasi struktur kimia, deskriptor molekul, dan cheminformatics</td></tr>
    <tr><td>7</td><td><code>openbabel</code></td><td>Konversi format file molekul dan preparasi struktur ligan</td></tr>
    <tr><td>8</td><td><code>mdanalysis</code></td><td>Analisis trajektori dan interaksi protein–ligan</td></tr>
    <tr><td>9</td><td><code>prolif</code></td><td>Analisis interaksi protein–ligan, termasuk hydrogen bond dan kontak hidrofobik</td></tr>
    <tr><td>10</td><td><code>seaborn</code></td><td>Membuat grafik statistik</td></tr>
    <tr><td>11</td><td><code>py3dmol</code></td><td>Visualisasi struktur molekul secara interaktif dalam 3D</td></tr>
    <tr><td>12</td><td><code>scipy</code></td><td>Komputasi ilmiah dan analisis matematis</td></tr>
    <tr><td>13</td><td><code>pandas</code></td><td>Pengolahan data tabular</td></tr>
    <tr><td>14</td><td><code>matplotlib</code></td><td>Pembuatan grafik dan visualisasi data</td></tr>
    <tr><td>15</td><td><code>biopandas</code></td><td>Membaca dan mengolah data struktur biomolekul, terutama file PDB</td></tr>
  </tbody>
</table>

#### 3. Import Drive dan Periksa GPU	
<details>
  <summary>Import Drive - Hubungkan ke Google Drive</b></summary>
	
```r
#@title ### **Import Google Drive**
#@markdown Click in the "Run" buttom to make your Google Drive accessible.
from google.colab import drive

drive.flush_and_unmount()
drive.mount('/content/drive', force_remount=True)
```

</details>
<details>
  <summary>Lihat Alokasi GPU</b></summary>
	
```r
#@title **Check if you correctly allocated GPU nodes**
import subprocess

try:
    # Using subprocess to run the command and capture output
    gpu_info = subprocess.check_output(["nvidia-smi"], text=True, stderr=subprocess.STDOUT)
    if "failed" in gpu_info.lower():
        print('Select the Runtime > "Change runtime type" menu to enable a GPU accelerator, ')
        print('and then re-execute this cell.')
    else:
        print(gpu_info)
except (subprocess.CalledProcessError, FileNotFoundError):
    print('Select the Runtime > "Change runtime type" menu to enable a GPU accelerator, ')
    print('and then re-execute this cell.')
```

</details>


### 🧬 PEMBUATAN TOPOLOGI - PARAMETER
---
Tahap pembuatan topologi bertujuan menetapkan parameter fisik dan kimia protein, ligan, air, serta ion agar sistem siap digunakan dalam simulasi Molecular Dynamics. Parameter seperti protein force field, water model, jenis ion, dan ligand force field menentukan representasi interaksi atomik serta karakteristik sistem selama simulasi.

<b>Tabel 2</b>. Jenis Parameter dan Topologi
<table>
  <thead>
    <tr>
      <th width="180">Kategori</th>
      <th width="150">Parameter</th>
      <th width="700">Perbedaan Utama</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td rowspan="2">Protein Force Field</td>
      <td><code>ff14SB</code></td>
      <td>Parameter protein AMBER versi 2014.</td>
    </tr>
    <tr>
      <td><code>ff19SB</code></td>
      <td>Pembaruan parameter backbone protein.</td>
    </tr>
    <tr>
      <td rowspan="2">Water Model</td>
      <td><code>TIP3P</code></td>
      <td>Model air tiga titik.</td>
    </tr>
    <tr>
      <td><code>OPC</code></td>
      <td>Model air empat titik.</td>
    </tr>
    <tr>
      <td rowspan="2">Ion Type</td>
      <td><code>NaCl</code></td>
      <td>Ion natrium dan klorida.</td>
    </tr>
    <tr>
      <td><code>KCl</code></td>
      <td>Ion kalium dan klorida.</td>
    </tr>
    <tr>
      <td>Ligand Force Field</td>
      <td><code>GAFF2</code></td>
      <td>Parameter ligan organik kecil.</td>
    </tr>
  </tbody>
</table>

#### 5. Please, provide the necessary input files below:		
<details>
  <summary>Input</summary>
  
```r
- protein.pdb
- ligand.pdb
- Protein_PDB_file_name								
- remove_waters								
- Ligand_PDB_file_name							
- Add_ligand_hydrogens
- Charge
- Google_Drive_Path

```
</details>
<details>
  <summary>Output</summary>
  
```r
- starting_end.pdb
- prepareforleap.in
- ligand_H.pdb
```

</details>

#### 6. Parameters to generate the protein topology:			
<details>
  <summary>Input</summary>
  
```r
  * Force_field : ffI9B							
	* Water_type : TIP3P									
	* Size_box
	* Ions : NaCl
	* Concentration : 0.15
	* Ligand_Force_field : GAFF2
```

</details>
<details>
  <summary>Output</summary>
  
```r
  * tleap.in
	* SYS.pdb
	* SYS_nw.prmtop
	* SYS_nw.crd
	* SYS_gaff2.prmtop
	* SYS_gaff2.crd
	* ligand.mol2
	* ligand.frcmod
	* ligand_h.pdb
	* ligand_h_sslink
	* ligand_h_renum.txt
	* ligand_h_nonprot.pdb
	* ligand_gaff.pdb
	* lig.lib
	* protein_ligand.pdb
```

</details>

#### 7. Show 3D structure
#### 8. View and check the Ligand Interaction Network (LigPlot)
- Output: initial.html
#### 9. Parameters for MD Equilibration protocol
<details>
  <summary>Output</summary>
  
```r
	* Jobname
	* Minimization_steps
	* Time
	* Integration_timestep
	* Temperature
	* Pressure
	* Force_constant
	* Write_the_trajectory
	* Write_the_log
```

</details>

#### 10. Runs an Equilibration MD simulation (NPT ensemble)
- ketika start :
		> Simulation details:

		Job name = /content/drive/MyDrive/dynamic/prot_lig_equil
		Coordinate file = /content/drive/MyDrive/dynamic/SYS_gaff2.crd
		PDB file = /content/drive/MyDrive/dynamic/SYS.pdb
		Topology file = /content/drive/MyDrive/dynamic/SYS_gaff2.prmtop
<details>
  <summary>Output</summary>
  
```r
  * prot_lig_equil.log
  * prot_lig_equil.dcd
  * prot_lig_equil.rst
  * prot_lig_equil.pdb
  * simulation_params.json
```

</details>
- Stop ketika sudah 1 ps


### 🧬 EQUILIBRASI - STABILISASI TEMPERATUR, TEKANAN, SISTEM ENERGI
---
Equilibrasi adalah tahap **persiapan sistem sebelum simulasi produksi** dalam Molecular Dynamics. Setelah sistem dibangun (protein + ligan + air + ion), sistem tidak langsung bisa disimulasikan — atom-atom berada dalam posisi yang 
belum stabil secara termodinamika. Tahap equilibrasi bertujuan membawa sistem ke kondisi keseimbangan fisik yang sesungguhnya.
- Jalankan conda colab sampai dengan pembuatan topologi
- Sebelum kita membuat file check point, jalankan sel "Parameters for MD Equilibration protocol" (untuk membuat file dcd) dan stop running (cukup stop 1 ps)

<img width="500" height="80" alt="image" src="https://github.com/user-attachments/assets/96734059-bb02-443b-9bd8-9da4faacf259" />

- Lalu jalankan kode dibawah:
#### Check point Equilibration
<details>
  <summary>Lihat Kode</summary>
  
```r
#@title **OPENMM: CHECKPOINT EQUILIBRATION NPT**

import os
import shutil
import time
import json
from google.colab import drive
from openmm import *
from openmm.app import *

print("SAVING PROGRESS...")

# 1. Mount drive
drive.mount('/content/drive', force_remount=True)

# 2. Define paths
Input = '/content/drive/MyDrive/fillyourfolder/' #@param {type:"string"}
workDir = Google_Drive_Path
full_jobname = os.path.join(workDir, jobname)

checkpoint_file = full_jobname + "_checkpoint.xml"
params_file = os.path.join(workDir, 'simulation_params.json')

# 3. Check if simulation object exists in memory
try:
    # Check if 'simulation' object exists
    if 'simulation' in locals() or 'simulation' in globals():
        print("Simulation object found, saving state...")
        
        # Save state as XML
        state = simulation.context.getState(getPositions=True, 
                                           getVelocities=True, 
                                           getParameters=True,
                                           getEnergy=True,
                                           getForces=True)
        
        with open(checkpoint_file, 'w') as f:
            f.write(XmlSerializer.serialize(state))
        print(f"State saved as XML: {checkpoint_file}")
        
        # Also save as binary checkpoint
        checkpoint_bin = full_jobname + "_checkpoint.bin"
        with open(checkpoint_bin, 'wb') as f:
            simulation.saveCheckpoint(f)
        print(f"Binary checkpoint saved: {checkpoint_bin}")
        
        # Get current step
        current_step = simulation.currentStep
        print(f"Current step: {current_step}")
        
        # 2.a Simulation parameters (Colab editable)
        Time = "10" #@param {type:"string"}
        Integration_timestep = "2" #@param ["0.5", "1", "2", "3", "4"]
        Temperature = "310" #@param {type:"string"}
        Pressure = 1 #@param {type:"string"}
        Force_constant = 700 #@param {type:"slider", min:0, max:2000, step:100}
        Write_the_trajectory = "10" #@param ["10", "100", "200", "500", "1000"]
        Write_the_log = "10" #@param ["10", "100", "200", "500", "1000"]
        Minimization_steps = "20000" #@param ["1000", "5000", "10000", "20000", "50000", "100000"]
        Total_steps = 5000000 #@param {type:"string"}

        # Save parameters
        params = {
            'Jobname': jobname,
            'Time': Time,
            'Integration_timestep': Integration_timestep,
            'Temperature': Temperature,
            'Pressure': Pressure,
            'Force_constant': Force_constan,
            'Write_the_trajectory': Write_the_trajectory,
            'Write_the_log': Write_the_log,
            'Minimization_steps': Minimization_steps,
            'Current_step': current_step,
            'Total_steps': Total_steps,
            'Percentage': (current_step/1000000)*100,
            'Timestamp': time.time()
        }
        
        with open(params_file, 'w') as f:
            json.dump(params, f, indent=4)
        print(f"Parameters saved: {params_file}")
        
    else:
        print("Simulation object not found in memory")
        print("Trying to save from existing files...")
        
except Exception as e:
    print(f"Error during save: {e}")
    print("Trying alternative save method...")

# 4. Backup all existing files
print("\nBACKING UP EXISTING FILES:")
files_to_check = [
    full_jobname + ".dcd",
    full_jobname + ".log", 
    full_jobname + ".rst",
    full_jobname + ".pdb",
    checkpoint_file,
    full_jobname + "_checkpoint.bin"
]

backup_dir = os.path.join(workDir, 'backup_' + str(int(time.time())))
os.makedirs(backup_dir, exist_ok=True)

files_copied = 0
for file_path in files_to_check:
    if os.path.exists(file_path):
        file_name = os.path.basename(file_path)
        backup_path = os.path.join(backup_dir, file_name)
        shutil.copy(file_path, backup_path)
        size = os.path.getsize(file_path)/1024/1024
        print(f"  {file_name} ({size:.1f} MB)")
        files_copied += 1

if files_copied == 0:
    print("  No files found!")
    print("  Checking manually:")
    !ls -la "{workDir}" | grep -i prot_lig

# 5. Check DCD file for progress
dcd_file = full_jobname + ".dcd"
if os.path.exists(dcd_file):
    try:
        # Simple method to check frames in DCD
        import struct
        with open(dcd_file, 'rb') as f:
            # Skip to numframes section
            f.seek(40)
            num_frames_bytes = f.read(4)
            if len(num_frames_bytes) == 4:
                num_frames = struct.unpack('<i', num_frames_bytes)[0]
                print(f"\nDCD file analysis:")
                print(f"   Frames: {num_frames}")
                print(f"   Simulated time: {num_frames * 10} ps")
                print(f"   Steps: ~{num_frames * 1000}")
            else:
                print("Could not read DCD header")
    except Exception as e:
        print(f"Error reading DCD: {e}")

# 6. Estimate from log file
log_file = full_jobname + ".log"
last_step   = None
Total_steps = int((float(Time) * 1_000_000) / float(Integration_timestep))

if os.path.exists(log_file):
    try:
        with open(log_file, 'r') as f:
            lines = f.readlines()
            if lines:
                for line in reversed(lines[-20:]):
                    if '"Progress (%)"' in line:
                        parts = line.split()
                        if len(parts) > 1:
                            step_str = parts[1]
                            if step_str.isdigit():
                                last_step = int(step_str)
                                print(f"\nFrom log file:")
                                print(f"   Last logged step: {last_step:,}")
                                print(f"   Progress: {last_step/Total_steps*100:.1f}%")
                                break
    except:
        pass

print("\n" + "="*60)
print("PROGRESS ESTIMATE:")
if last_step is not None:
    print(f"   Last step : {last_step:,}")
    print(f"   Progress  : {last_step/Total_steps*100:.1f}%")
    print(f"   Remaining : {Total_steps-last_step:,} steps")
else:
    print("   Could not determine progress (log not found or not parsed)")
print("="*60)

print("\nBACKUP PROCESS COMPLETED!")
print(f"Backup folder: {backup_dir}")
print("\nIMPORTANT: Copy backup folder to safe location!")
Backup_file = '/content/drive/MyDrive/fillyourfolder/'  #@param {type:"string"}
workDir = Google_Drive_Path

!cp -r "{backup_dir}" "{workDir}/MD_BACKUP/"

print(f"\nBackup selesai ke folder: {workDir}/MD_BACKUP/")

print("\nSafe to close Colab now.")
```

</details>

#### Run Equilibration
<details>
  <summary>Lihat Kode</summary>
  
```r
#@title **OPENMM: CONTINUE RUNS AN EQUILIBRATION (NPT ensemble) FROM CHECKPOINT**
#@markdown Now, let's equilibrate our system! This version will auto-continue if checkpoint exists.

###########################################
import openmm as mm
from openmm import *
from openmm.app import *
from openmm.unit import *
import pytraj as pt
from sys import stdout, exit, stderr
import os, math, fnmatch, json, time, shutil

#############################################
# ===== AUTO-DETECT AND CONTINUE FEATURE =====
print("="*70)
print("CHECKING FOR PREVIOUS SIMULATION CHECKPOINT")
print("="*70)

# Define checkpoint file path
checkpoint_file = os.path.join(workDir, f"{Jobname}_checkpoint.xml")
checkpoint_bin = os.path.join(workDir, f"{Jobname}_checkpoint.bin")
params_file = os.path.join(workDir, 'simulation_params.json')

restart = False
current_step = 0
total_steps = 0

# Check for checkpoint files
if os.path.exists(checkpoint_file) or os.path.exists(checkpoint_bin):
    print("CHECKPOINT FOUND! Previous simulation detected.")
    print("Options:")
    print("1. Continue from checkpoint (recommended)")
    print("2. Start fresh (delete checkpoint files)")
    
    # Auto-select continue
    restart = True
    print("\nAuto-selecting: CONTINUE FROM CHECKPOINT")
    
    # Load parameters if available
    if os.path.exists(params_file):
        with open(params_file, 'r') as f:
            saved_params = json.load(f)
        current_step = saved_params.get('Current_step', 0)
        total_steps = saved_params.get('Total_steps', 
            int(float(Time)*1000 / (float(dt_eq) if dt_eq else 2)))
        print(f"Previous progress: {current_step:,} / {total_steps:,} steps")
        print(f"Progress: {current_step/total_steps*100:.1f}%")
    else:
        # Estimate from DCD file
        dcd_file = os.path.join(workDir, f"{Jobname}.dcd")
        if os.path.exists(dcd_file):
            try:
                import struct
                with open(dcd_file, 'rb') as f:
                    f.seek(40)
                    num_frames_bytes = f.read(4)
                    if len(num_frames_bytes) == 4:
                        num_frames = struct.unpack('<i', num_frames_bytes)[0]
                        current_step = num_frames * 1000  # Approximate
                        print(f"Estimated from DCD: {current_step:,} steps")
            except:
                pass
    
else:
    print("NO CHECKPOINT FOUND. Starting new simulation.")
    restart = False

print("="*70)

#############################################
# Defining MD simulation parameters
jobname = os.path.join(workDir, Jobname)
coordinatefile = crd
pdbfile = pdb
topologyfile = top

time_ps = float(Time)*1000
simulation_time = float(time_ps)*picosecond
dt = int(dt_eq)*femtosecond
temperature = float(temperature_eq)*kelvin
savcrd_freq = int(write_the_trajectory_eq)*picosecond
print_freq = int(write_the_log_eq)*picosecond
pressure = float(pressure_eq)*bar
restraint_fc = int(Force_constant)

nsteps = int(simulation_time.value_in_unit(picosecond)/dt.value_in_unit(picosecond))
nprint = int(print_freq.value_in_unit(picosecond)/dt.value_in_unit(picosecond))
nsavcrd = int(savcrd_freq.value_in_unit(picosecond)/dt.value_in_unit(picosecond))

# Update total steps if from checkpoint
if restart and total_steps > 0:
    nsteps = total_steps
else:
    total_steps = nsteps

#############################################
# Defining functions to use below:
def backup_old_log(pattern, string):
    result = []
    for root, dirs, files in os.walk("./"):
        for name in files:
            if fnmatch.fnmatch(name, pattern):
                try:
                    number = int(name[-2])
                    avail = isinstance(number, int)
                    if avail == True:
                        result.append(number)
                except:
                    pass
    if len(result) > 0:
        maxnumber = max(result)
    else:
        maxnumber = 0
    backup_file = "\#" + string + "." + str(maxnumber + 1) + "#"
    os.system("mv " + string + " " + backup_file)
    return backup_file

def restraints(system, crd, fc, restraint_array):
    boxlx = system.getDefaultPeriodicBoxVectors()[0][0].value_in_unit(nanometers)
    boxly = system.getDefaultPeriodicBoxVectors()[1][1].value_in_unit(nanometers)
    boxlz = system.getDefaultPeriodicBoxVectors()[2][2].value_in_unit(nanometers)
    
    if fc > 0:
        posresPROT = CustomExternalForce('k*periodicdistance(x, y, z, x0, y0, z0)^2;')
        posresPROT.addPerParticleParameter('k')
        posresPROT.addPerParticleParameter('x0')
        posresPROT.addPerParticleParameter('y0')
        posresPROT.addPerParticleParameter('z0')
        
        for atom1 in restraint_array:
            atom1 = int(atom1)
            xpos = crd.positions[atom1].value_in_unit(nanometers)[0]
            ypos = crd.positions[atom1].value_in_unit(nanometers)[1]
            zpos = crd.positions[atom1].value_in_unit(nanometers)[2]
            posresPROT.addParticle(atom1, [fc, xpos, ypos, zpos])
        
        system.addForce(posresPROT)
    
    return system
##############################################

#############################################
print("\n> Simulation details:\n")
print("\tJob name = " + jobname)
print("\tMode = " + ("CONTINUE" if restart else "NEW"))
print("\tCoordinate file = " + str(coordinatefile))
print("\tPDB file = " + str(pdbfile))
print("\tTopology file = " + str(topologyfile))

print("\n\tSimulation_time = " + str(simulation_time))
print("\tIntegration timestep = " + str(dt))
print("\tTotal number of steps = " + str(nsteps))
print("\tCurrent step = " + str(current_step))
print("\tRemaining steps = " + str(nsteps - current_step))

print("\n\tSave coordinates each " + str(savcrd_freq))
print("\tPrint in log file each " + str(print_freq))

print("\n\tTemperature = " + str(temperature))
print("\tPressure = " + str(pressure))
#############################################

print("\n> Setting the system:\n")

if restart:
    # ===== CONTINUE FROM CHECKPOINT =====
    print("\t- Continuing from checkpoint...")
    
    # First check which checkpoint file exists
    if os.path.exists(checkpoint_file):
        print(f"\t- Loading XML checkpoint: {checkpoint_file}")
        with open(checkpoint_file, 'r') as f:
            checkpoint_data = f.read()
    elif os.path.exists(checkpoint_bin):
        print(f"\t- Loading binary checkpoint: {checkpoint_bin}")
        checkpoint_data = checkpoint_bin
    else:
        print("\t- ERROR: Checkpoint file not found!")
        restart = False
    
    if restart:
        # Load topology and create system
        print("\t- Reading topology and structure file...")
        prmtop = AmberPrmtopFile(topologyfile)
        inpcrd = AmberInpcrdFile(coordinatefile)
        
        print("\t- Creating system and setting parameters...")
        system = prmtop.createSystem(
            nonbondedMethod=PME,
            nonbondedCutoff=1.0*nanometers,
            constraints=HBonds,
            rigidWater=True,
            ewaldErrorTolerance=0.0005
        )
        
        print("\t- Applying restraints. Force Constant = " + str(Force_constant) + "kJ/mol")
        pt_system = pt.iterload(coordinatefile, topologyfile)
        pt_topology = pt_system.top
        restraint_array = pt.select_atoms('!(:H*) & !(:WAT) & !(:Na+) & !(:Cl-) & !(:Mg+) & !(:K+)', pt_topology)
        system = restraints(system, inpcrd, restraint_fc, restraint_array)
        
        print("\t- Setting barostat...")
        system.addForce(MonteCarloBarostat(pressure, temperature))
        
        print("\t- Setting integrator...")
        integrator = LangevinIntegrator(temperature, 1.0, dt)
        integrator.setConstraintTolerance(0.000001)
        
        # Create simulation
        simulation = Simulation(prmtop.topology, system, integrator)
        
        # Load checkpoint
        try:
            if isinstance(checkpoint_data, str) and checkpoint_data.startswith('<?xml'):
                # Load from XML
                state = XmlSerializer.deserialize(checkpoint_data)
                simulation.context.setState(state)
            else:
                # Load from binary
                with open(checkpoint_data, 'rb') as f:
                    simulation.loadCheckpoint(f)
            
            print(f"\t- Checkpoint loaded successfully!")
            
        except Exception as e:
            print(f"\t- ERROR loading checkpoint: {e}")
            print("\t- Starting from beginning instead...")
            restart = False

if not restart:
    # ===== START NEW SIMULATION =====
    print("\t- Starting new simulation...")
    
    print("\t- Reading topology and structure file...")
    prmtop = AmberPrmtopFile(topologyfile)
    inpcrd = AmberInpcrdFile(coordinatefile)
    
    print("\t- Creating system and setting parameters...")
    system = prmtop.createSystem(
        nonbondedMethod=PME,
        nonbondedCutoff=1.0*nanometers,
        constraints=HBonds,
        rigidWater=True,
        ewaldErrorTolerance=0.0005
    )
    
    print("\t- Applying restraints. Force Constant = " + str(Force_constant) + "kJ/mol")
    pt_system = pt.iterload(coordinatefile, topologyfile)
    pt_topology = pt_system.top
    restraint_array = pt.select_atoms('!(:H*) & !(:WAT) & !(:Na+) & !(:Cl-) & !(:Mg+) & !(:K+)', pt_topology)
    system = restraints(system, inpcrd, restraint_fc, restraint_array)
    
    print("\t- Setting barostat...")
    system.addForce(MonteCarloBarostat(pressure, temperature))
    
    print("\t- Setting integrator...")
    integrator = LangevinIntegrator(temperature, 1.0, dt)
    integrator.setConstraintTolerance(0.000001)
    
    simulation = Simulation(prmtop.topology, system, integrator)
    simulation.context.setPositions(inpcrd.positions)
    if inpcrd.boxVectors is not None:
        simulation.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
    
    print("\t- Energy minimization: " + str(Minimization_steps) + " steps")
    simulation.minimizeEnergy(tolerance=10*kilojoule/mole/nanometer, maxIterations=int(Minimization_steps))
    print("\t-> Potential Energy = " + str(simulation.context.getState(getEnergy=True).getPotentialEnergy()))
    
    print("\t- Setting initial velocities...")
    simulation.context.setVelocitiesToTemperature(temperature)
    
    current_step = 0

#############################################
# Setup file names
dcd_file = jobname + ".dcd"
log_file = jobname + ".log"
rst_file = jobname + ".rst"
pdb_file = jobname + ".pdb"

# Check if files already exist for append mode
append_dcd = os.path.exists(dcd_file) and restart
append_log = os.path.exists(log_file) and restart

print(f"\n> Output files:")
print(f"\tDCD: {'APPEND' if append_dcd else 'NEW'} -> {dcd_file}")
print(f"\tLOG: {'APPEND' if append_log else 'NEW'} -> {log_file}")
print(f"\tRST: {rst_file}")
print(f"\tPDB: {pdb_file}")

# Create reporters
print("\n> Setting up reporters...")

# DCD reporter
if append_dcd:
    dcd = DCDReporter(dcd_file, nsavcrd, append=True)
    print("\t- Appending to existing DCD file")
else:
    dcd = DCDReporter(dcd_file, nsavcrd)
    print("\t- Creating new DCD file")

simulation.reporters.append(dcd)

# Log reporter
if append_log:
    log_reporter = StateDataReporter(log_file, nprint,
        step=True, kineticEnergy=True, potentialEnergy=True,
        totalEnergy=True, temperature=True, volume=True, speed=True,
        append=True)
    print("\t- Appending to existing log file")
else:
    log_reporter = StateDataReporter(log_file, nprint,
        step=True, kineticEnergy=True, potentialEnergy=True,
        totalEnergy=True, temperature=True, volume=True, speed=True)
    print("\t- Creating new log file")

simulation.reporters.append(log_reporter)

# Console output
simulation.reporters.append(StateDataReporter(stdout, nprint,
    step=True, speed=True, progress=True,
    totalSteps=nsteps, remainingTime=True, separator='\t\t'))

# ===== CHECKPOINT SAVING FUNCTION =====
def save_checkpoint():
    """Save current simulation state"""
    try:
        # Save as XML
        state = simulation.context.getState(getPositions=True, getVelocities=True)
        with open(checkpoint_file, 'w') as f:
            f.write(XmlSerializer.serialize(state))
        
        # Save as binary
        with open(checkpoint_bin, 'wb') as f:
            simulation.saveCheckpoint(f)
        
        # Save parameters
        params = {
            'Jobname': Jobname,
            'Time': Time,
            'dt_eq': dt_eq,
            'temperature_eq': temperature_eq,
            'pressure_eq': pressure_eq,
            'Force_constant': Force_constant,
            'write_the_trajectory_eq': write_the_trajectory_eq,
            'write_the_log_eq': write_the_log_eq,
            'Minimization_steps': Minimization_steps,
            'Current_step': simulation.currentStep,
            'Total_steps': nsteps,
            'Percentage': simulation.currentStep/nsteps*100,
            'Timestamp': time.time()
        }
        
        with open(params_file, 'w') as f:
            json.dump(params, f, indent=4)
        
        return True
    except Exception as e:
        print(f"Error saving checkpoint: {e}")
        return False

# ===== RUN SIMULATION WITH CHECKPOINTS =====
print(f"\n> {'Continuing' if restart else 'Starting'} simulation...")
print(f"> Current step: {current_step:,} / Total steps: {nsteps:,}")
print(f"> Remaining: {nsteps - current_step:,} steps")

# Calculate steps to run
steps_to_run = nsteps - current_step

if steps_to_run > 0:
    # Run in chunks to allow periodic checkpoint saving
    chunk_size = 50000  # Run 50,000 steps at a time
    checkpoint_interval = 10000  # Save checkpoint every 10,000 steps
    
    steps_completed = 0
    last_checkpoint_step = current_step
    
    try:
        while steps_completed < steps_to_run:
            # Calculate steps for this chunk
            steps_this_chunk = min(chunk_size, steps_to_run - steps_completed)
            
            print(f"\n> Running {steps_this_chunk:,} steps "
                  f"({steps_completed:,}/{steps_to_run:,} completed)...")
            
            # Run the chunk
            simulation.step(steps_this_chunk)
            steps_completed += steps_this_chunk
            
            # Save checkpoint periodically
            if (simulation.currentStep - last_checkpoint_step) >= checkpoint_interval:
                print("> Saving checkpoint...")
                if save_checkpoint():
                    print(f"> Checkpoint saved at step {simulation.currentStep:,}")
                    last_checkpoint_step = simulation.currentStep
            
            # Print progress
            progress = (current_step + steps_completed) / nsteps * 100
            print(f"> Progress: {progress:.1f}%")
            
    except KeyboardInterrupt:
        print("\n> SIMULATION INTERRUPTED BY USER")
        print("> Saving checkpoint before exit...")
        if save_checkpoint():
            print(f"> Checkpoint saved at step {simulation.currentStep:,}")
            print("> You can continue later by running this cell again.")
        else:
            print("> ERROR: Could not save checkpoint!")
        
        # Clear reporters
        simulation.reporters.clear()
        print("> Safe to close Colab.")
        
    except Exception as e:
        print(f"\n> ERROR during simulation: {e}")
        print("> Attempting to save checkpoint...")
        save_checkpoint()
        
    else:
        # Simulation completed successfully
        print(f"\n> Simulation completed!")
        print(f"> Total steps run: {simulation.currentStep:,}")
        
        # Save final checkpoint
        print("> Saving final checkpoint...")
        save_checkpoint()
        
        # Save final state files
        print("> Writing final state files...")
        state = simulation.context.getState(getPositions=True, getVelocities=True)
        with open(rst_file, 'w') as f:
            f.write(XmlSerializer.serialize(state))
        
        last_frame = int(simulation.currentStep/nsavcrd)
        print("> Writing coordinate file (frame = " + str(last_frame) + ")...")
        positions = simulation.context.getState(getPositions=True).getPositions()
        PDBFile.writeFile(simulation.topology, positions, open(pdb_file, 'w'))
        
        print("\n> All files saved:")
        print(f"   - {dcd_file} (trajectory)")
        print(f"   - {log_file} (log)")
        print(f"   - {rst_file} (restart)")
        print(f"   - {pdb_file} (final structure)")
        print(f"   - {checkpoint_file} (checkpoint for continue)")
        
        # Clear reporters
        simulation.reporters.clear()
        
else:
    print("\n> Simulation already completed!")
    print(f"> Total steps: {nsteps:,}")
    print("> No additional steps to run.")

print("\n> Finished!")
```

</details>
<details>
  <summary>Check output files equilibration</summary>
  
```r
#@title **OPENMM : CHECK INPUT-OUTPUT FILES EQUILIBRATION**
# =============================================================================
# INPUT CONFIGURATION
# =============================================================================

from google.colab import drive
drive.mount("/content/drive")

Google_Drive_Path = '/content/drive/MyDrive/lama' #@param {type:"string"}
workDir = Google_Drive_Path

# =============================================================================
# IMPORTS
# =============================================================================
import os
import json
import numpy as np

from openmm import *
from openmm.app import *
from openmm.unit import *

# =============================================================================
# VALIDATE WORKING DIRECTORY
# =============================================================================
if not os.path.exists(workDir):
    raise FileNotFoundError(
        "Working directory not found:\n" + workDir
    )

print("=" * 80)
print("MD FILES INTEGRITY CHECK")
print("=" * 80)
print("Working directory:")
print(workDir)
print("-" * 80)

# =============================================================================
# COLLECT MD FILES
# =============================================================================
md_files = []
for f in os.listdir(workDir):
    if any(f.lower().endswith(ext) for ext in
           [".dcd", ".rst", ".log", ".pdb", ".prmtop",
            ".crd", ".inpcrd", ".json"]):
        md_files.append(f)

print("Number of MD-related files found:", len(md_files))

# =============================================================================
# FILE CHECK FUNCTIONS
# =============================================================================
def check_dcd_file(filepath):
    try:
        with open(filepath, "rb") as f:
            magic = f.read(4)
        size_mb = os.path.getsize(filepath) / 1024 / 1024
        # OpenMM DCD format berbeda dari CHARMM/NAMD
        # DCD tetap valid meski magic number berbeda
        if magic not in [b"CORD", b"DROC"]:
            return True, f"{size_mb:.1f} MB (OpenMM DCD format)"
        return True, f"{size_mb:.1f} MB"
    except Exception as e:
        return False, str(e)

def check_json_file(filepath):
    try:
        with open(filepath) as f:
            data = json.load(f)
        return True, f"{len(data)} keys"
    except Exception as e:
        return False, str(e)

def check_prmtop_file(filepath):
    try:
        size = os.path.getsize(filepath)
        with open(filepath) as f:
            first = f.readline()
        if size > 100000 and ("%FLAG" in first or "VERSION" in first):
            return True, f"{size/1024/1024:.1f} MB"
        return False, "Invalid PRMTOP format"
    except Exception as e:
        return False, str(e)

def check_log_file(filepath):
    try:
        size = os.path.getsize(filepath)
        if size == 0:
            return False, "Empty log file"
        with open(filepath, 'r') as f:
            lines = f.readlines()
        last_step = None
        for line in reversed(lines):
            parts = line.split(',')
            if len(parts) >= 2 and parts[0].strip().isdigit():
                last_step = int(parts[0].strip())
                break
        if last_step is not None:
            return True, f"{size/1024:.1f} KB | last step: {last_step:,}"
        return True, f"{size/1024:.1f} KB (step not parsed)"
    except Exception as e:
        return False, str(e)

# =============================================================================
# FILE INTEGRITY REPORT
# =============================================================================
print("\n" + "=" * 80)
print("FILE INTEGRITY REPORT")
print("=" * 80)
print(f"{'FILE':<40} {'TYPE':<12} {'STATUS':<10} DETAILS")
print("-" * 80)

file_results = []

for fname in sorted(md_files):
    path = os.path.join(workDir, fname)

    if fname.endswith(".dcd"):
        ftype = "DCD"
        ok, details = check_dcd_file(path)
    elif fname.endswith(".json"):
        ftype = "JSON"
        ok, details = check_json_file(path)
    elif fname.endswith(".prmtop"):
        ftype = "PRMTOP"
        ok, details = check_prmtop_file(path)
    elif fname.endswith(".log"):
        ftype = "LOG"
        ok, details = check_log_file(path)
    elif fname.endswith(".rst"):
        ftype = "RESTART"
        ok = os.path.getsize(path) > 1000
        details = f"{os.path.getsize(path)/1024:.1f} KB"
    elif fname.endswith(".pdb"):
        ftype = "PDB"
        ok = os.path.getsize(path) > 1000
        details = f"{os.path.getsize(path)/1024:.1f} KB"
    else:
        ftype = "OTHER"
        ok = True
        details = f"{os.path.getsize(path)/1024:.1f} KB"

    status = "OK" if ok else "CORRUPT"
    print(f"{fname:<40} {ftype:<12} {status:<10} {details}")
    file_results.append(ok)

# =============================================================================
# SUMMARY
# =============================================================================
print("\n" + "=" * 80)
print("SUMMARY")
print("=" * 80)
print("Total files checked :", len(file_results))
print("OK files            :", sum(file_results))
print("Problematic files   :", len(file_results) - sum(file_results))

# =============================================================================
# OPENMM EQUILIBRATION VALIDATION
# =============================================================================
def validate_equilibration_openmm(prmtop_file, rst_file,
                                  target_temp=298, test_steps=50):

    print("\n" + "=" * 80)
    print("OPENMM EQUILIBRATION VALIDATION")
    print("=" * 80)

    try:
        prmtop = AmberPrmtopFile(prmtop_file)

        # Deteksi format rst: XML (OpenMM) atau AMBER inpcrd
        with open(rst_file, 'r') as f:
            first_line = f.read(5)

        system = prmtop.createSystem(
            nonbondedMethod=PME,
            nonbondedCutoff=1.0 * nanometer,
            constraints=HBonds
        )

        integrator = LangevinIntegrator(
            target_temp * kelvin,
            1.0 / picosecond,
            0.002 * picoseconds
        )

        simulation = Simulation(prmtop.topology, system, integrator)

        if first_line.startswith("<?xml") or first_line.startswith("<Stat"):
            # Format OpenMM XML State
            print("RST format       : OpenMM XML State")
            with open(rst_file, 'r') as f:
                state_xml = f.read()
            state = XmlSerializer.deserialize(state_xml)
            simulation.context.setState(state)
        else:
            # Format AMBER inpcrd
            print("RST format       : AMBER inpcrd")
            inpcrd = AmberInpcrdFile(rst_file)
            simulation.context.setPositions(inpcrd.positions)
            if inpcrd.boxVectors is not None:
                simulation.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
            simulation.context.setVelocitiesToTemperature(target_temp * kelvin)

        state = simulation.context.getState(
            getEnergy=True,
            getPositions=True
        )

        potE = state.getPotentialEnergy().value_in_unit(kilojoule_per_mole)

        if not np.isfinite(potE):
            return False, "Potential energy is NaN or infinite"

        simulation.step(test_steps)

        print("Temperature used :", f"{target_temp} K")
        print("Potential Energy :", f"{potE:.1f} kJ/mol")
        print("Short MD test    :", f"{test_steps} steps completed")

        return True, "Equilibration state is physically valid"

    except Exception as e:
        return False, "OpenMM validation failed: " + str(e)

# =============================================================================
# FINAL EQUILIBRATION STATUS
# =============================================================================
print("\n" + "=" * 80)
print("FINAL EQUILIBRATION STATUS")
print("=" * 80)

prmtop_path = os.path.join(workDir, "SYS_gaff2.prmtop")
crd_path    = os.path.join(workDir, "SYS_gaff2.crd")
rst_path    = os.path.join(workDir, "prot_lig_equil.rst")

# Ambil Temperature dari parameter Arantes
# Default 298 K sesuai nilai default Arantes
try:
    target_temp = int(Temperature)
    print(f"Temperature      : {target_temp} K (from simulation parameters)")
except NameError:
    target_temp = 298
    print(f"Warning: Temperature not defined, using Arantes default {target_temp} K")
    print("  → Run 'Parameters for MD Equilibration' cell first for correct value")

if all(os.path.exists(p) for p in [prmtop_path, crd_path, rst_path]):
    ok, message = validate_equilibration_openmm(
        prmtop_path,
        rst_path,
        target_temp=target_temp
    )
    print("STATUS  :", "VALID" if ok else "INVALID")
    print("MESSAGE :", message)
else:
    missing = [p for p in [prmtop_path, crd_path, rst_path]
               if not os.path.exists(p)]
    print("Equilibration files incomplete. Missing:")
    for m in missing:
        print(f"  - {os.path.basename(m)}")

print("\n" + "=" * 80)
print("INTEGRITY CHECK COMPLETE")
print("=" * 80)

```
</details>

<b>Tabel 3</b>. Contoh Analisis Hasil Equilibrasi 
<table>
  <thead>
    <tr>
      <th width="60">No.</th>
      <th width="250">Nama File</th>
      <th width="100">Tipe</th>
      <th width="100">Status</th>
      <th width="500">Detail</th>
    </tr>
  </thead>
  <tbody>
    <tr><td>1</td><td><code>N5.pdb</code></td><td>PDB</td><td>OK</td><td>2.2 KB</td></tr>
    <tr><td>2</td><td><code>SYS.pdb</code></td><td>PDB</td><td>OK</td><td>3000.3 KB</td></tr>
    <tr><td>3</td><td><code>SYS_gaff2.crd</code></td><td>OTHER</td><td>OK</td><td>1585.1 KB</td></tr>
    <tr><td>4</td><td><code>SYS_gaff2.prmtop</code></td><td>PRMTOP</td><td>OK</td><td>8.1 MB</td></tr>
    <tr><td>5</td><td><code>SYS_nw.crd</code></td><td>OTHER</td><td>OK</td><td>171.2 KB</td></tr>
    <tr><td>6</td><td><code>SYS_nw.pdb</code></td><td>PDB</td><td>OK</td><td>314.3 KB</td></tr>
    <tr><td>7</td><td><code>SYS_nw.prmtop</code></td><td>PRMTOP</td><td>OK</td><td>2.1 MB</td></tr>
    <tr><td>8</td><td><code>ligand_H.pdb</code></td><td>PDB</td><td>OK</td><td>3.7 KB</td></tr>
    <tr><td>9</td><td><code>ligand_gaff.pdb</code></td><td>PDB</td><td>OK</td><td>2.4 KB</td></tr>
    <tr><td>10</td><td><code>ligand_h.pdb</code></td><td>PDB</td><td>OK</td><td>2.9 KB</td></tr>
    <tr><td>11</td><td><code>ligand_h_nonprot.pdb</code></td><td>PDB</td><td>OK</td><td>3.0 KB</td></tr>
    <tr><td>12</td><td><code>prot_lig_equil.dcd</code></td><td>DCD</td><td>OK</td><td>1017.9 MB (OpenMM DCD format)</td></tr>
    <tr><td>13</td><td><code>prot_lig_equil.log</code></td><td>LOG</td><td>OK</td><td>196.5 KB; last step: 10,000,000</td></tr>
    <tr><td>14</td><td><code>prot_lig_equil.pdb</code></td><td>PDB</td><td>OK</td><td>3518.3 KB</td></tr>
    <tr><td>15</td><td><code>prot_lig_equil.rst</code></td><td>RESTART</td><td>OK</td><td>7174.9 KB</td></tr>
    <tr><td>16</td><td><code>protein.pdb</code></td><td>PDB</td><td>OK</td><td>188.4 KB</td></tr>
    <tr><td>17</td><td><code>protein_ligand.pdb</code></td><td>PDB</td><td>OK</td><td>189.0 KB</td></tr>
    <tr><td>18</td><td><code>simulation_params.json</code></td><td>JSON</td><td>OK</td><td>13 keys</td></tr>
    <tr><td>19</td><td><code>starting_end.pdb</code></td><td>PDB</td><td>OK</td><td>186.1 KB</td></tr>
  </tbody>
</table>


### 🧬 NPT ENSEMBLE — MD PRODUCTION
---

MD Production (Molecular Dynamics Production) adalah tahap utama dalam simulasi Molecular Dynamics (MD) ketika protein dan ligan dibiarkan bergerak mengikuti hukum fisika (dari  equilibrasi) untuk mengamati kestabilan dan perilaku kompleks protein–ligan terhadap waktu.
#### Checkpoint: Runs a Production MD simulation (NPT ensemble) after equilibration
<details>
  <summary>Lihat Kode</summary>
  
```r
#@title **OPENMM: START CHECKPOINT MD PRODUCTION**

import os
import json
import time
from google.colab import drive
from openmm import *
from openmm.app import *
from openmm.unit import *

print("="*80)
print("CONTINUE PRODUCTION FROM EXACT CHECKPOINT")
print("="*80)

# 1. Mount Drive
drive.mount('/content/drive')

# 2. Set paths
Input = '/content/drive/MyDrive/fillyourfolder/' #@param {type:"string"}
workDir = Google_Drive_Path
production_jobname = 'prot_lig_prod'

# 3. CHECKPOINT ANALYSIS
print("\n ANALYZING CHECKPOINT FILES...")

# Checkpoint files
checkpoint_xml = os.path.join(workDir, f"{production_jobname}_prod_checkpoint.xml")
checkpoint_bin = os.path.join(workDir, f"{production_jobname}_prod_checkpoint.bin")
params_file = os.path.join(workDir, 'production_params.json')

# Check which checkpoint exists
if os.path.exists(checkpoint_xml):
    print(f"XML checkpoint found: {checkpoint_xml}")
    checkpoint_file = checkpoint_xml
    checkpoint_type = 'xml'
elif os.path.exists(checkpoint_bin):
    print(f"Binary checkpoint found: {checkpoint_bin}")
    checkpoint_file = checkpoint_bin
    checkpoint_type = 'binary'
else:
    print(f"No checkpoint file found!")
    checkpoint_file = None

# 4. CHECK EXISTING PRODUCTION FILES PROPERLY
print("\n CHECKING EXISTING PRODUCTION FILES...")

# Searching of DCD file
existing_dcds = []
for f in os.listdir(workDir):
    if f.startswith(production_jobname + '_') and f.endswith('.dcd'):
        # Extract stride number: prot_lig_prod_1.dcd → 1
        try:
            # Remove extension
            name_no_ext = f[:-4]  # remove .dcd
            # Split by underscore
            parts = name_no_ext.split('_')
            # Last part should be number
            if parts[-1].isdigit():
                stride_num = int(parts[-1])
                existing_dcds.append((stride_num, f))
        except:
            pass

if existing_dcds:
    print(f"Found {len(existing_dcds)} DCD files:")
    for stride_num, filename in sorted(existing_dcds):
        file_path = os.path.join(workDir, filename)
        size_mb = os.path.getsize(file_path) / (1024*1024)
        print(f"  • Stride {stride_num}: {filename} ({size_mb:.1f} MB)")
    
    # Get maximum stride number
    max_stride = max([s for s, _ in existing_dcds])
    print(f"\n Maximum stride found: {max_stride}")
    
    # Check if this stride is complete
    rst_file = os.path.join(workDir, f"{production_jobname}_{max_stride}.rst")
    if os.path.exists(rst_file):
        print(f"Stride {max_stride} is COMPLETE (.rst file exists)")
        next_stride = max_stride + 1
    else:
        print(f"Stride {max_stride} is INCOMPLETE (no .rst file)")
        print(f"   There's a checkpoint, so stride {max_stride} was interrupted")
        next_stride = max_stride  # Continue this stride
    
else:
    print("No existing DCD files found.")
    next_stride = 1

# 5. LOAD PARAMETERS FROM CHECKPOINT
if checkpoint_file and os.path.exists(params_file):
    try:
        with open(params_file, 'r') as f:
            params = json.load(f)
        
        print("\n LOADED CHECKPOINT PARAMETERS:")
        saved_stride = params.get('Current_stride', 1)
        saved_step_in_stride = params.get('Current_step_in_stride', 0)
        total_steps_completed = params.get('Total_steps_completed', 0)
        
        print(f"  • Saved stride: {saved_stride}")
        print(f"  • Step in stride: {saved_step_in_stride:,}")
        print(f"  • Total steps completed: {total_steps_completed:,}")
        
        # Use saved values
        current_stride = saved_stride
        current_step_in_stride = saved_step_in_stride
        
    except Exception as e:
        print(f"Error loading parameters: {e}")
        current_stride = next_stride
        current_step_in_stride = 0
else:
    current_stride = next_stride
    current_step_in_stride = 0

print("\n" + "="*80)
print("CONTINUE SETTINGS")
print("="*80)
print(f"Production job: {production_jobname}")
print(f"Current stride: {current_stride}")
print(f"Step in stride: {current_step_in_stride:,}")
print(f"Checkpoint file: {checkpoint_file}")
print("="*80)

# 6. NOW RUN THE SIMULATION
print("\n READY TO CONTINUE PRODUCTION")
print("Run the modified Production MD simulation cell now.")
print("It will use these settings to continue from checkpoint.")
```

</details>

#### Runs a Production MD simulation (NPT ensemble) after equilibration
<details>
  <summary>Lihat Kode</summary>
  
```r
#@title **OPENMM: RUN MD PRODUCTION FROM CHECKPOINT**

###########################################
import openmm as mm
from openmm import *
from openmm.app import *
from openmm.unit import *
from sys import stdout, exit, stderr
import os, math, fnmatch, json, time, shutil

print("="*80)
print("PRODUCTION MD - CONTINUE FROM CHECKPOINT")
print("="*80)

# ===== SET VARIABLES MANUALLY =====
Input = '/content/drive/MyDrive/fillyourfolder/' #@param {type:"string"}
workDir = Google_Drive_Path

# From previous analysis
current_stride = 1  # Will be updated later
current_step_in_stride = 0  # Will be updated from checkpoint

# Checkpoint files
checkpoint_xml = os.path.join(workDir, f"{production_jobname}_prod_checkpoint.xml")
checkpoint_bin = os.path.join(workDir, f"{production_jobname}_prod_checkpoint.bin")
params_file = os.path.join(workDir, 'production_params.json')

# Production parameters (editable in Colab)
stride_time_prod = 10 #@param {type:"string"}  # 10 ns
Number_of_strides = 1 #@param {type:"string"}
dt_prod = 2 #@param ["0.5", "1", "2", "3", "4"]  # 2 fs
temperature_prod = 310 #@param {type:"string"}  # K
pressure_prod = 1 #@param {type:"string"}  # bar
write_the_trajectory_prod = 10 #@param ["10", "100", "200", "500", "1000"]  # ps
write_the_log_prod = 10 #@param ["10", "100", "200", "500", "1000"]  # ps

# Production parameters (according to previous run)
stride_time_prod = stride_time_prod  # ns
Number_of_strides = Number_of_strides
dt_prod = dt_prod  # fs
temperature_prod = temperature_prod  # K
pressure_prod = pressure_prod  # bar
write_the_trajectory_prod = write_the_trajectory_prod  # ps
write_the_log_prod = write_the_log_prod  # ps

# File paths
crd = os.path.join(workDir, 'SYS_gaff2.crd')
top = os.path.join(workDir, 'SYS_gaff2.prmtop')
Equilibrated_PDB = 'prot_lig_equil.pdb'
State_file = 'prot_lig_equil.rst'

# ===== LOAD CHECKPOINT DATA =====
print("\nLOADING CHECKPOINT DATA...")

if os.path.exists(params_file):
    with open(params_file, 'r') as f:
        params = json.load(f)
    
    current_stride = params.get('Current_stride', 1)
    current_step_in_stride = params.get('Current_step_in_stride', 0)
    total_steps_completed = params.get('Total_steps_completed', 0)
    
    print(f"Loaded from checkpoint:")
    print(f"  Current stride: {current_stride}")
    print(f"  Step in stride: {current_step_in_stride:,}")
    print(f"  Total steps completed: {total_steps_completed:,}")
else:
    print("No parameter file found. Starting from beginning.")

# ===== CALCULATE SIMULATION PARAMETERS =====
stride_time_ps = float(stride_time_prod) * 1000
stride_time = float(stride_time_ps) * picosecond
nstride = int(Number_of_strides)
dt = int(dt_prod) * femtosecond
temperature = float(temperature_prod) * kelvin
savcrd_freq = int(write_the_trajectory_prod) * picosecond
print_freq = int(write_the_log_prod) * picosecond
pressure = float(pressure_prod) * bar

nsteps_per_stride = int(stride_time.value_in_unit(picosecond) / dt.value_in_unit(picosecond))
nprint = int(print_freq.value_in_unit(picosecond) / dt.value_in_unit(picosecond))
nsavcrd = int(savcrd_freq.value_in_unit(picosecond) / dt.value_in_unit(picosecond))

# Calculate remaining steps
steps_remaining_in_stride = nsteps_per_stride - current_step_in_stride

print("\n" + "="*60)
print("PRODUCTION SETUP")
print("="*60)
print(f"Current stride: {current_stride}/{nstride}")
print(f"Step in stride: {current_step_in_stride:,}/{nsteps_per_stride:,}")
print(f"Steps remaining: {steps_remaining_in_stride:,}")
print(f"Progress in stride: {current_step_in_stride/nsteps_per_stride*100:.1f}%")
print("="*60)

# ===== SETUP SYSTEM =====
print("\nSETTING UP SYSTEM...")

# Load topology
prmtop = AmberPrmtopFile(top)
inpcrd = AmberInpcrdFile(crd)

# Create system
system = prmtop.createSystem(
    nonbondedMethod=PME,
    nonbondedCutoff=1.0*nanometers,
    constraints=HBonds,
    rigidWater=True,
    ewaldErrorTolerance=0.0005
)

# Add barostat
system.addForce(MonteCarloBarostat(pressure, temperature))

# Create integrator
integrator = LangevinIntegrator(temperature, 1.0, dt)
integrator.setConstraintTolerance(0.000001)

# Create simulation
simulation = Simulation(prmtop.topology, system, integrator)

# ===== LOAD CHECKPOINT =====
print(f"\nLOADING CHECKPOINT...")

checkpoint_loaded = False
if os.path.exists(checkpoint_xml):
    try:
        with open(checkpoint_xml, 'r') as f:
            state_xml = f.read()
        state = XmlSerializer.deserialize(state_xml)
        simulation.context.setState(state)
        checkpoint_loaded = True
        print("Loaded from XML checkpoint")
    except Exception as e:
        print(f"Error loading XML: {e}")

if not checkpoint_loaded and os.path.exists(checkpoint_bin):
    try:
        with open(checkpoint_bin, 'rb') as f:
            simulation.loadCheckpoint(f)
        checkpoint_loaded = True
        print("Loaded from binary checkpoint")
    except Exception as e:
        print(f"Error loading binary: {e}")

if not checkpoint_loaded:
    print("Could not load checkpoint. Loading from equilibration restart...")
    equil_rst_file = os.path.join(workDir, State_file)
    if os.path.exists(equil_rst_file):
        with open(equil_rst_file, 'r') as f:
            simulation.context.setState(XmlSerializer.deserialize(f.read()))
        print("Loaded from equilibration restart")
    else:
        print("No restart file. Using initial coordinates.")
        simulation.context.setPositions(inpcrd.positions)
        if inpcrd.boxVectors is not None:
            simulation.context.setPeriodicBoxVectors(*inpcrd.boxVectors)

# Set simulation step
simulation.currentStep = current_step_in_stride + ((current_stride - 1) * nsteps_per_stride)
print(f"Set current step to: {simulation.currentStep:,}")

# ===== SETUP REPORTERS =====
print(f"\nSETTING UP REPORTERS...")

# File names for current stride
dcd_file = os.path.join(workDir, f"{production_jobname}_{current_stride}.dcd")
log_file = os.path.join(workDir, f"{production_jobname}_{current_stride}.log")
rst_file = os.path.join(workDir, f"{production_jobname}_{current_stride}.rst")

# Check if files already exist
append_dcd = os.path.exists(dcd_file) and current_step_in_stride > 0
append_log = os.path.exists(log_file) and current_step_in_stride > 0

print(f"DCD file: {dcd_file} ({'APPEND' if append_dcd else 'NEW'})")
print(f"LOG file: {log_file} ({'APPEND' if append_log else 'NEW'})")

# Clear existing reporters
simulation.reporters.clear()

# DCD reporter
dcd = DCDReporter(dcd_file, nsavcrd, append=append_dcd)
firstdcdstep = simulation.currentStep + nsavcrd
dcd._dcd = DCDFile(dcd._out, simulation.topology, simulation.integrator.getStepSize(), 
                  firstdcdstep, nsavcrd)
simulation.reporters.append(dcd)

# Log reporter
simulation.reporters.append(StateDataReporter(log_file, nprint,
    step=True, kineticEnergy=True, potentialEnergy=True,
    totalEnergy=True, temperature=True, volume=True, speed=True,
    append=append_log))

# Console reporter
simulation.reporters.append(StateDataReporter(stdout, nprint,
    step=True, speed=True, progress=True,
    totalSteps=nsteps_per_stride * nstride,
    remainingTime=True, separator='\t\t'))

print("Reporters ready")

# ===== CHECKPOINT SAVE FUNCTION =====
def save_production_checkpoint():
    """Save production checkpoint"""
    try:
        # Save state
        state = simulation.context.getState(getPositions=True, getVelocities=True)
        with open(checkpoint_xml, 'w') as f:
            f.write(XmlSerializer.serialize(state))
        
        # Save binary
        with open(checkpoint_bin, 'wb') as f:
            simulation.saveCheckpoint(f)
        
        # Save parameters
        current_total_steps = simulation.currentStep
        current_stride_step = current_total_steps - ((current_stride - 1) * nsteps_per_stride)
        
        params = {
            'Production_Jobname': production_jobname,
            'Current_stride': current_stride,
            'Current_step_in_stride': current_stride_step,
            'Total_steps_completed': current_total_steps,
            'Timestamp': time.time(),
            'Save_time': time.strftime('%Y-%m-%d %H:%M:%S')
        }
        
        with open(params_file, 'w') as f:
            json.dump(params, f, indent=4)
        
        return True
    except Exception as e:
        print(f"Error saving checkpoint: {e}")
        return False

# ===== RUN SIMULATION =====
print(f"\n" + "="*80)
print(f"STARTING/RESUMING PRODUCTION")
print(f"Stride: {current_stride}")
print(f"Starting from step: {simulation.currentStep:,}")
print(f"Target step: {nsteps_per_stride * current_stride:,}")
print(f"Steps to run: {steps_remaining_in_stride:,}")
print("="*80)

if steps_remaining_in_stride > 0:
    # Run in chunks
    chunk_size = 50000
    checkpoint_interval = 10000
    
    steps_completed = 0
    last_checkpoint_step = current_step_in_stride
    
    try:
        while steps_completed < steps_remaining_in_stride:
            steps_this_chunk = min(chunk_size, steps_remaining_in_stride - steps_completed)
            
            print(f"\nRunning {steps_this_chunk:,} steps "
                  f"({steps_completed:,}/{steps_remaining_in_stride:,} in stride)...")
            
            simulation.step(steps_this_chunk)
            steps_completed += steps_this_chunk
            
            # Update current position
            current_step_in_stride = last_checkpoint_step + steps_completed
            
            # Save checkpoint periodically
            if (current_step_in_stride - last_checkpoint_step) >= checkpoint_interval:
                print("Saving checkpoint...")
                if save_production_checkpoint():
                    print(f"Checkpoint saved at step {simulation.currentStep:,}")
                    last_checkpoint_step = current_step_in_stride
            
            # Progress
            stride_progress = current_step_in_stride / nsteps_per_stride * 100
            print(f"Stride progress: {stride_progress:.1f}%")
        
        # Stride completed
        print(f"\n" + "="*60)
        print(f"STRIDE {current_stride} COMPLETED!")
        print("="*60)
        
        # Save final state
        print("Saving final files...")
        state = simulation.context.getState(getPositions=True, getVelocities=True)
        with open(rst_file, 'w') as f:
            f.write(XmlSerializer.serialize(state))
        
        # Clean up checkpoint
        for f in [checkpoint_xml, checkpoint_bin, params_file]:
            if os.path.exists(f):
                os.remove(f)
                print(f"Removed: {os.path.basename(f)}")
        
        print("\nPRODUCTION SIMULATION COMPLETED!")
        
    except KeyboardInterrupt:
        print(f"\n" + "="*60)
        print("SIMULATION INTERRUPTED")
        print("="*60)
        
        print("Saving checkpoint before exit...")
        if save_production_checkpoint():
            print(f"Checkpoint saved at step {simulation.currentStep:,}")
            print(f"Progress: {current_step_in_stride/nsteps_per_stride*100:.1f}%")
            print("\nYou can continue later by running this cell again.")
        else:
            print("Failed to save checkpoint!")
        
    finally:
        simulation.reporters.clear()
        
else:
    print(f"\nStride {current_stride} already completed!")

print("\n" + "="*80)
print("PROCESS COMPLETED")
print("="*80)
```

</details>

#### Perbaikan 12 - 16 - 2026: Simulasi dan sekaligus menyimpan trajectory
<details>
  <summary>Lihat Kode</summary>
  
```r
#@title **OPENMM: PRODUCTION MD & AUTO CONCATENATE-ALIGN**
#@markdown Runs production MD (automatic resume from checkpoint) and every N ns
#@markdown concatenates + aligns trajectories, without stopping the simulation.

import os, json, time, shutil, struct, tempfile
import openmm as mm
from openmm import *
from openmm.app import *
from openmm.unit import *
from sys import stdout
import pytraj as pt

try:
    if not os.path.isdir('/content/drive/MyDrive'):
        from google.colab import drive
        drive.mount('/content/drive')
except ImportError:
    pass

# ============================ PARAMETERS ============================
#@markdown ### **Folder & file names**
Google_Drive_Path = '/content/drive/MyDrive/TEST_1' #@param {type:"string"}
Jobname = "prot_lig_prod" #@param {type:"string"}
Equilibrated_PDB = 'prot_lig_equil.pdb' #@param {type:"string"}
State_file = 'prot_lig_equil.rst' #@param {type:"string"}

#@markdown ### **Production** (Number_of_strides = TOTAL desired strides, e.g. 10 x 10 ns = 100 ns)
Stride_Time = "1" #@param {type:"string"}
First_stride = "1" #@param {type:"string"}
Number_of_strides = "1" #@param {type:"string"}
Integration_timestep = "2" #@param ["0.5", "1", "2", "3", "4"]
Temperature = 310 #@param {type:"string"}
Pressure = 1 #@param {type:"string"}
Write_the_trajectory = "10" #@param ["10", "100", "200", "500", "1000"]
Write_the_log = "10" #@param ["10", "100", "200", "500", "1000"]
Checkpoint_every_ps = 100 #@param {type:"number"}

#@markdown ### **Auto concatenate & align**
Auto_concatenate = True #@param {type:"boolean"}
Concatenate_every_ns = 1 #@param {type:"number"}
Skip = "1" #@param ["1", "2", "5", "10", "20", "50"]
Output_format = "dcd" #@param ["dcd", "pdb", "trr", "xtc"]
Remove_waters = "yes" #@param ["yes", "no"]

# ============================ DERIVED VALUES ============================
workDir = Google_Drive_Path
production_jobname = Jobname
if not os.path.isdir(workDir):
    raise FileNotFoundError(f"Folder not found: {workDir}")

first_stride = int(First_stride)
nstride = int(Number_of_strides)
last_stride = first_stride + nstride - 1

dt_ps = float(Integration_timestep) / 1000.0
dt = float(Integration_timestep) * femtosecond
temperature = float(Temperature) * kelvin
pressure = float(Pressure) * bar

nsteps_per_stride = int(round(float(Stride_Time) * 1000 / dt_ps))
nprint = int(round(float(Write_the_log) / dt_ps))
nsavcrd = int(round(float(Write_the_trajectory) / dt_ps))
chunk_steps = max(nsavcrd, int(round(float(Checkpoint_every_ps) / dt_ps)))
chunk_steps -= chunk_steps % nsavcrd          # multiple of DCD write frequency
concat_every_steps = int(round(float(Concatenate_every_ns) * 1000 / dt_ps))

# Variable names used by the analysis cells in the notebook
stride_traj = Skip
traj_save_freq = Write_the_trajectory
trajectory_saved_frequency = Write_the_trajectory
stride_time = Stride_Time
Number_of_strides_str = Number_of_strides

# ============================ FILE PATHS ============================
crd = os.path.join(workDir, 'SYS_gaff2.crd')
top = os.path.join(workDir, 'SYS_gaff2.prmtop')
top_nw = os.path.join(workDir, 'SYS_gaff2_nw.prmtop')
pdb = os.path.join(workDir, Equilibrated_PDB)
equil_rst_file = os.path.join(workDir, State_file)

# Checkpoint names are intentionally kept so old checkpoints remain readable
checkpoint_xml = os.path.join(workDir, f"{production_jobname}_prod_checkpoint.xml")
checkpoint_bin = os.path.join(workDir, f"{production_jobname}_prod_checkpoint.bin")
params_file = os.path.join(workDir, 'production_params.json')

output_prefix = f"{first_stride}-{last_stride}"
nw_dcd = os.path.join(workDir, f"{Jobname}{output_prefix}_nw.{Output_format}")
whole_dcd = os.path.join(workDir, f"{Jobname}{output_prefix}_whole.{Output_format}")

LOCAL_TMP = os.path.join(tempfile.gettempdir(), "md_autoconcat")
os.makedirs(LOCAL_TMP, exist_ok=True)

def dcd_path(n): return os.path.join(workDir, f"{production_jobname}_{n}.dcd")
def log_path(n): return os.path.join(workDir, f"{production_jobname}_{n}.log")
def rst_path(n): return os.path.join(workDir, f"{production_jobname}_{n}.rst")
def cache_path(n):
    tag = "nw" if Remove_waters == "yes" else "whole"
    return os.path.join(workDir, f"{production_jobname}_{n}_{tag}_skip{Skip}_imaged.dcd")

# ============================ HELPERS ============================
dcd = None            # Active DCDReporter (used for flushing)
simulation = None
current_stride = None
traj = traj_load = pdb_ref = None
traj_dcd_check = False
simulation_ns = number_frames_analysis = 0

def _atomic_write_text(path, text):
    tmp = path + ".tmp"
    with open(tmp, 'w') as f:
        f.write(text)
    os.replace(tmp, path)

def flush_dcd():
    if dcd is not None and not dcd._out.closed:
        dcd._out.flush()

DCD_HEADER_BYTES = 276   # DCD header written by OpenMM

def trim_dcd(path, keep_frames, natoms):
    """Trim DCD frames (OpenMM) that exceed the checkpoint and fix the frame count in the header.
    Returns the final number of frames, or None if the file format is unrecognized (file is left untouched)."""
    frame_bytes = 56 + 3 * (8 + 4 * natoms)          # unit cell + x, y, z
    size = os.path.getsize(path)
    with open(path, 'r+b') as f:
        head = f.read(DCD_HEADER_BYTES)
        ok = (len(head) == DCD_HEADER_BYTES and head[4:8] == b'CORD'
              and struct.unpack('<i', head[268:272])[0] == natoms
              and struct.unpack('<i', head[48:52])[0] == 1)
        if not ok:
            return None
        n_file = (size - DCD_HEADER_BYTES) // frame_bytes
        keep = min(n_file, keep_frames)
        first_step, interval = struct.unpack('<2i', head[12:20])
        f.seek(8);  f.write(struct.pack('<i', keep))
        f.seek(20); f.write(struct.pack('<i', first_step + keep * interval))
        f.truncate(DCD_HEADER_BYTES + keep * frame_bytes)
    return keep

def save_production_checkpoint():
    try:
        flush_dcd()
        state = simulation.context.getState(getPositions=True, getVelocities=True)
        _atomic_write_text(checkpoint_xml, XmlSerializer.serialize(state))
        tmp = checkpoint_bin + ".tmp"
        with open(tmp, 'wb') as f:
            simulation.saveCheckpoint(f)
        os.replace(tmp, checkpoint_bin)
        total = simulation.currentStep
        params = {
            'Production_Jobname': production_jobname,
            'Current_stride': current_stride,
            'Current_step_in_stride': total - (current_stride - 1) * nsteps_per_stride,
            'Total_steps_completed': total,
            'Timestamp': time.time(),
            'Save_time': time.strftime('%Y-%m-%d %H:%M:%S'),
        }
        _atomic_write_text(params_file, json.dumps(params, indent=4))   # written last
        return True
    except Exception as e:
        print(f"Error saving checkpoint: {e}")
        return False

def load_checkpoint():
    if os.path.exists(checkpoint_xml):
        try:
            with open(checkpoint_xml, 'r') as f:
                simulation.context.setState(XmlSerializer.deserialize(f.read()))
            return "XML"
        except Exception as e:
            print(f"Failed to read XML checkpoint: {e}")
    if os.path.exists(checkpoint_bin):
        try:
            with open(checkpoint_bin, 'rb') as f:
                simulation.loadCheckpoint(f)
            return "binary"
        except Exception as e:
            print(f"Failed to read binary checkpoint: {e}")
    return None

# ---------------- concatenate & align ----------------
def _process_dcd(src, dst):
    """Single DCD file: remove waters (optional) + autoimage -> dst (written atomically)."""
    local = os.path.join(LOCAL_TMP, "proc_tmp.dcd")
    t = pt.load(src, top, stride=int(Skip))
    if Remove_waters == "yes":
        res = t.strip(':WAT')
        t = res if res is not None else t
    pt.write_traj(local, t.iterframe(autoimage=True), overwrite=True, options='dcd')
    shutil.copyfile(local, dst + ".part")
    os.replace(dst + ".part", dst)
    os.remove(local)
    del t

def concat_and_align(label=""):
    global traj, pdb_ref, traj_dcd_check, simulation_ns, number_frames_analysis
    t0 = time.time()
    if Remove_waters == "yes":
        if not os.path.exists(top_nw):
            pt.load_topology(top)['!:WAT'].save(top_nw)
        ref_top, final = top_nw, nw_dcd
    else:
        ref_top, final = top, whole_dcd

    parts = []
    for n in range(first_stride, last_stride + 1):
        src = dcd_path(n)
        if not os.path.exists(src) or os.path.getsize(src) <= DCD_HEADER_BYTES:
            continue
        if os.path.exists(rst_path(n)):                 # stride finished -> result saved permanently
            dst = cache_path(n)
            if not os.path.exists(dst):
                _process_dcd(src, dst)
            parts.append(dst)
        else:                                           # stride in progress -> copy first (flush), then process
            flush_dcd()
            snap = os.path.join(LOCAL_TMP, f"snap_{n}.dcd")
            shutil.copyfile(src, snap)
            live = os.path.join(LOCAL_TMP, f"live_{n}.dcd")
            _process_dcd(snap, live)
            os.remove(snap)
            parts.append(live)
    if not parts:
        print("[concat] no frames to process yet.")
        return

    merged = pt.load(parts, ref_top)
    n_frames = merged.n_frames
    root, ext = os.path.splitext(final)
    local_out = os.path.join(LOCAL_TMP, "merged_tmp" + ext)
    pt.write_traj(local_out, merged.iterframe(rmsfit=0), overwrite=True, options=Output_format)
    shutil.copyfile(local_out, final + ".part")
    os.replace(final + ".part", final)
    os.remove(local_out)
    del merged

    traj, pdb_ref, traj_dcd_check = final, ref_top, True
    number_frames_analysis = n_frames
    simulation_ns = n_frames * int(Skip) * float(Write_the_trajectory) / 1000.0
    print(f"[concat] {label}: {n_frames} frames ({simulation_ns:.2f} ns) -> {os.path.basename(final)} "
          f"[{time.time() - t0:.0f} s]")

def safe_concat(label=""):
    if not Auto_concatenate:
        return
    try:
        concat_and_align(label)
    except Exception as e:
        print(f"[concat] FAILED ({type(e).__name__}: {e}). Simulation continues.")

# ============================ STATUS DETECTION ============================
resume, start_stride, resume_step = False, None, 0
if os.path.exists(params_file):
    try:
        with open(params_file, 'r') as f:
            params = json.load(f)
        s = int(params.get('Current_stride', first_stride))
        st = int(params.get('Current_step_in_stride', 0))
        if os.path.exists(rst_path(s)):
            print(f"Old production_params.json ignored (stride {s} already finished).")
        elif st > 0:
            resume, start_stride, resume_step = True, s, st
    except Exception as e:
        print(f"Failed to read {params_file}: {e}")
if not resume:
    pending = [n for n in range(first_stride, last_stride + 1) if not os.path.exists(rst_path(n))]
    start_stride = pending[0] if pending else None

print("=" * 80)
print("PRODUCTION MD - RESUME + AUTO CONCATENATE")
print("=" * 80)
print(f"Stride          : {first_stride}..{last_stride} x {Stride_Time} ns ({nsteps_per_stride:,} steps/stride)")
print(f"Starting from   : " + ("all strides already finished" if start_stride is None else
      f"stride {start_stride}, step {resume_step:,}" + (" (RESUME checkpoint)" if resume else "")))
print(f"Checkpoint      : every {chunk_steps * dt_ps:.0f} ps | Concatenate: " +
      (f"every {Concatenate_every_ns} ns" if Auto_concatenate else "off"))
print("=" * 80)

# ============================ RUN PRODUCTION ============================
if start_stride is not None:
    prmtop = AmberPrmtopFile(top)
    inpcrd = AmberInpcrdFile(crd)
    system = prmtop.createSystem(nonbondedMethod=PME, nonbondedCutoff=1.0 * nanometers,
                                 constraints=HBonds, rigidWater=True, ewaldErrorTolerance=0.0005)
    system.addForce(MonteCarloBarostat(pressure, temperature))
    integrator = LangevinIntegrator(temperature, 1.0, dt)
    integrator.setConstraintTolerance(0.000001)
    simulation = Simulation(prmtop.topology, system, integrator)
    natoms = system.getNumParticles()

    state_ready = False     # True = positions/velocities already in memory from previous stride
    try:
        for n in range(start_stride, last_stride + 1):
            if os.path.exists(rst_path(n)):
                print(f"Stride {n} already finished, skipping.")
                state_ready = False
                continue
            current_stride = n
            resuming = resume and n == start_stride
            step_in_stride = resume_step if resuming else 0
            base_step = (n - 1) * nsteps_per_stride

            # ---- load state ----
            if resuming:
                how = load_checkpoint()
                if how is None:
                    raise RuntimeError("Checkpoint could not be loaded. Stopping to avoid restarting from scratch "
                                       "with an incorrect step counter. Check the checkpoint file on Drive.")
                print(f"State loaded from {how} checkpoint (stride {n}, step {step_in_stride:,})")
            elif not state_ready:
                prev = rst_path(n - 1) if n > 1 else None
                if prev and os.path.exists(prev):
                    src_state = prev
                elif n == 1 and os.path.exists(equil_rst_file):
                    src_state = equil_rst_file
                elif n == 1:
                    src_state = None
                else:
                    raise FileNotFoundError(f"Restart file for stride {n - 1} not found: {prev}")
                if src_state:
                    with open(src_state, 'r') as f:
                        simulation.context.setState(XmlSerializer.deserialize(f.read()))
                    print(f"State loaded from {os.path.basename(src_state)}")
                else:
                    simulation.context.setPositions(inpcrd.positions)
                    if inpcrd.boxVectors is not None:
                        simulation.context.setPeriodicBoxVectors(*inpcrd.boxVectors)
                    print("No equilibration restart: using initial coordinates.")
            simulation.currentStep = base_step + step_in_stride
            simulation.context.setTime((base_step + step_in_stride) * dt_ps * picosecond)

            # ---- reporters ----
            dcd_file, log_file = dcd_path(n), log_path(n)
            append_dcd = resuming and os.path.exists(dcd_file)
            append_log = resuming and os.path.exists(log_file)
            if append_dcd:
                expected = step_in_stride // nsavcrd
                kept = trim_dcd(dcd_file, expected, natoms)
                if kept is None:
                    print("WARNING: unrecognized DCD format, file left as-is (normal append).")
                else:
                    print(f"DCD trimmed/checked: {kept} frames retained (expected {expected}).")
                    if kept < expected:
                        print(f"WARNING: DCD is missing {expected - kept} frames compared to the checkpoint "
                              f"(Drive sync may not be complete). There will be a time gap in the trajectory.")
            elif resuming:
                print("WARNING: DCD for this stride not found; frames before the checkpoint will be missing.")
            elif os.path.exists(dcd_file):
                bak = f"{dcd_file}.old{int(time.time())}"
                os.replace(dcd_file, bak)
                print(f"Old DCD moved to {os.path.basename(bak)} (stride restarted from scratch).")

            simulation.reporters.clear()
            dcd = DCDReporter(dcd_file, nsavcrd, append=append_dcd)
            if not append_dcd:
                dcd._dcd = DCDFile(dcd._out, simulation.topology, simulation.integrator.getStepSize(),
                                   simulation.currentStep + nsavcrd, nsavcrd)
            simulation.reporters.append(dcd)
            simulation.reporters.append(StateDataReporter(
                log_file, nprint, step=True, kineticEnergy=True, potentialEnergy=True, totalEnergy=True,
                temperature=True, volume=True, speed=True, append=append_log))
            simulation.reporters.append(StateDataReporter(
                stdout, nprint, step=True, speed=True, progress=True,
                totalSteps=last_stride * nsteps_per_stride, remainingTime=True, separator='\t\t'))

            # ---- run per chunk ----
            stride_end = n * nsteps_per_stride
            last_concat_step = simulation.currentStep
            print(f"\n>>> Stride {n}: step {simulation.currentStep - base_step:,} -> {nsteps_per_stride:,}")
            while simulation.currentStep < stride_end:
                simulation.step(min(chunk_steps, stride_end - simulation.currentStep))
                if simulation.currentStep < stride_end:
                    save_production_checkpoint()
                    pct = (simulation.currentStep - base_step) / nsteps_per_stride * 100
                    print(f"Stride {n}: {pct:.1f}%")
                    if Auto_concatenate and simulation.currentStep - last_concat_step >= concat_every_steps:
                        safe_concat(f"stride {n} @ {pct:.0f}%")
                        last_concat_step = simulation.currentStep

            # ---- stride finished ----
            print(f"\nSTRIDE {n} FINISHED")
            simulation.reporters.clear()
            dcd._out.close()
            state = simulation.context.getState(getPositions=True, getVelocities=True)
            _atomic_write_text(rst_path(n), XmlSerializer.serialize(state))
            for f_ in (checkpoint_xml, checkpoint_bin, params_file):
                if os.path.exists(f_):
                    os.remove(f_)
            safe_concat(f"stride {n} finished")
            state_ready = True

    except KeyboardInterrupt:
        print("\nINTERRUPTED.")
        if current_stride is not None and not os.path.exists(rst_path(current_stride)):
            if save_production_checkpoint():
                print("Checkpoint saved. Run this cell again to continue.")
            else:
                print("Failed to save checkpoint!")
            safe_concat("interruption")
    finally:
        if simulation is not None:
            simulation.reporters.clear()
        if dcd is not None and not dcd._out.closed:
            dcd._out.close()
else:
    print("All strides already finished.")
    safe_concat("end")

# ============================ PREPARE ANALYSIS VARIABLES ============================
if Auto_concatenate and traj is not None and os.path.exists(traj):
    traj_load = pt.load(traj, pdb_ref)
    print(traj_load)
    print(f"Analysis variables ready: traj, pdb_ref, traj_load, simulation_ns={simulation_ns:.2f}, "
          f"number_frames_analysis={number_frames_analysis}")

print("\n" + "=" * 80)
print("DONE")
print("=" * 80)
```

</details>

<b>Keterangan</b> : Jika anda ingin jeda MD Production, anda cukup langsung ke tahap "Checkpoint: Runs a Production MD simulation (NPT ensemble) after equilibration". Anda tidak perlu membuat file prot_lig_equil.pdb dan prot_lig_equil.rst (tahap "Running a MD Production), menjalankan tahap tersebut akan memuat kerusakan file mengakibatkan grafik interaksi energi anda berantakan.

Ketika simulasi terputus, profuksi akan secara kontinu dari titik presisi terakhir di mana ia terputus. Misalkan simulasi 50 ns (terputus saat 25): 
- Apabila simulasi Anda tiba-tiba mati di tengah jalan (misalnya pada 25.4 ns), file checkpoint XML tersebut akan menyimpan koordinat persis pada posisi 25.4 ns tersebut.
- Proses Resuming: Ketika  menjalankan sel produksi kembali, skrip akan:
Membaca file XML tersebut.
- Menyetel posisi atom dan kecepatan kembali ke titik 25.4 ns.
- Memulai simulasi dari langkah ke-12.700.000 (25.4 ns) dan melanjutkan sisanya hingga selesai, lalu menyambungkan (append) hasil barunya langsung ke dalam file trajektori .dcd yang sudah ada.

### 📝 DAFTAR PUSTAKA
---
- Agosta, F., & Cozzini, P. (2024). A Combined Molecular Dynamics and Hydropathic INTeraction (HINT) Approach to Investigate Protein Flexibility: The PPARγ Case Study. Molecules, 29(10), 2234. https://doi.org/10.3390/molecules29102234
- Arantes, P. R., Polêto, M. D., Pedebos, C., & Ligabue-Braun, R. (2021). Making it Rain: Cloud-Based Molecular Simulations for Everyone. Journal of Chemical Information and Modeling, 61(10), 4852–4856. https://doi.org/10.1021/acs.jcim.1c00998
- Braun, E., Gilmer, J., Mayes, H. B., Mobley, D. L., Monroe, J. I., Prasad, S., & Zuckerman, D. M. (2018). Best Practices for Foundations in Molecular Simulations [Article v1.0]. Living Journal of Computational Molecular Science, 1(1), 5957. https://doi.org/10.33011/livecoms.1.1.5957
- Fedai, M., Kwansa, A. L., & Yingling, Y. (2025). Cloud-based molecular dynamics simulations with AMBER: An interactive “collabortutorial” via Google Colab. Elsevier BV. https://doi.org/10.2139/ssrn.5282789
- Gallo, M. T., Grant, B. J., Teodoro, M. L., Melton, J., Cieplak, P., Phillips, G. N., Jr., & Stec, B. (2009). Novel procedure for thermal equilibration in molecular dynamics simulation. Molecular Simulation, 35(5), 349–357. https://doi.org/10.1080/08927020802647272



