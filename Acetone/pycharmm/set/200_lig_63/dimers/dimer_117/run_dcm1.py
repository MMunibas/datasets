# Test Script to import PhysNet as energy function in CHARMM via PyCHARMM

# Basics
import os
import sys
import ctypes
import pandas
import numpy as np

# ASE
from ase import Atoms
from ase import io
import ase.units as units

# PyCHARMM
import pycharmm
import pycharmm.generate as gen
import pycharmm.ic as ic
import pycharmm.coor as coor
import pycharmm.energy as energy
import pycharmm.dynamics as dyn
import pycharmm.nbonds as nbonds
import pycharmm.minimize as minimize
import pycharmm.crystal as crystal
import pycharmm.image as image
import pycharmm.psf as psf
import pycharmm.read as read
import pycharmm.write as write
import pycharmm.settings as settings
import pycharmm.lingo as stream
import pycharmm.select as select
import pycharmm.shake as shake
import pycharmm.cons_fix as cons_fix
import pycharmm.cons_harm as cons_harm
from pycharmm.lib import charmm as libcharmm
import pycharmm.lib as lib

# Asparagus
sys.path.insert(0, '/cluster/home/chaton/ASPARAGUS/Asparagus')
from asparagus import Asparagus

# Step 0: Load parameter files
#-----------------------------------------------------------


stream.charmm_script("""
! protein topology and parameter
open read card unit 10 name lig.top
read  rtf card unit 10

open read card unit 20 name lig.par
read para card unit 20 flex
""")

#import sys
#sys.exit()

settings.set_bomb_level(-3)
settings.set_warn_level(-1)

# Step 1: Generate System
#-----------------------------------------------------------

for i in range(0, 191):
    pdb_filename = f'dimer_{i}.pdb'
    
    # Check if the file exists before executing CHARMM commands
    if os.path.exists(pdb_filename):
        print(f"Processing {pdb_filename}...")  # Debugging output
        stream.charmm_script(f'OPEN UNIT 10 READ CARD NAME {pdb_filename}')
        stream.charmm_script('READ SEQUENCE PDB UNIT 10')
        stream.charmm_script('GENERATE LIG')
        stream.charmm_script('REWIND UNIT 10')
        stream.charmm_script('READ COOR PDB UNIT 10')
        stream.charmm_script('CLOSE UNIT 10')
    else:
        print(f"Skipping {pdb_filename}, file not found.")

write.psf_card("system.psf")


"""
OPEN UNIT 40 CARD READ NAME 14charges.dcm
DCM IUDCM 40 TSHIFT
CLOSE UNIT 40
"""


# Step 2: CHARMM Setup
#-----------------------------------------------------------

# Non-bonding parameter
dict_nbonds = {
    'atom': True,
    'vdw': True,
    'vswitch': True,
    'cutnb': 100.0,
    'ctofnb': 94.0,
    'ctonnb': 90.0,
    'cutim': 14,
    'lrc': False,
    'inbfrq': -1,
    'imgfrq': -1
    }
nbond = pycharmm.NonBondedScript(**dict_nbonds)
nbond.run()


# Energy
#energy.show()

# Step 3: Asparagus Setup
#-----------------------------------------------------------

# Load Asparagus model
ml_model =Asparagus(config='/cluster/home/chaton/jctc_review/DD/dd_ace.json')

# Get atomic number from ASE atoms object
#ml_Z = ase_ammonia.get_atomic_numbers()
ml_Z = [6, 6, 6, 8, 1, 1, 1, 1, 1, 1]

# Prepare PhysNet input parameter
ml_selection = pycharmm.SelectAtoms(seg_id='LIG')
ml_Z = ml_Z*(ml_selection._n_selected//len(ml_Z))

# Initialize PhysNet calculator
calc = pycharmm.MLpot(
    ml_model,
    ml_Z,
    ml_selection,
    ml_charge=0,
    ml_fq=True,
)

# Custom energy
energy.show()

#stream.charmm_script('mini sd ')
#write.coor_pdb("mini.pdb")
exit()
########################################################################################################################################################################t#


