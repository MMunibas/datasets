<p align="center">
On Data Sets for Machine-Learned Energy Functions<br>
Meuwly Group, University of Basel
</p>

# General

The present repository provides access to the quantum chemical reference data sets, trained
machine-learned potential energy surfaces (ML-PESs) and evaluation scripts that are described
in detail in Reference [1]. The work examines how the quality, composition and configurational
coverage of a data set determine the accuracy, transferability and stability of the resulting
ML-PES. This is illustrated for five representative applications:

1. **Conformational sampling** – the tripeptides cationic trialanine (cAAA), Ala-Phe-Ala (AFA) and Ala-Met-Ala (AMA)
2. **Chemical reactions** – the Menshutkin methyl-transfer reaction (NN-based PES, PhysNet) and the O + O<sub>2</sub> system (kernel-based PES, RKHS)
3. **Condensed phase** – acetone clusters (acetone)<sub>n</sub> with a many-body decomposition of the interaction energy
4. **Extension across chemical space** – the anti-Criegee intermediates CF<sub>n</sub>H<sub>3-n</sub>CHOO (n = 0–3)
5. **Hybrid / mixed electronic-structure data sets** – unimolecular decomposition of syn-CH<sub>3</sub>CHOO using MP2, CCSD(T) and CASPT2 reference energies

The NN-based ML-PESs are based on PhysNet [2] and were trained with PhysNet or the Asparagus
toolkit [3]; the kernel-based PES uses reproducing kernel Hilbert spaces (RKHS).
This repository contains instructions for the installation and dependencies, a description of
the different data sets and PESs, followed by examples on using the ML-PESs. The ab initio raw
data are available in *data/* and the trained models in *models/*, each organised by
system (see the table below).

<!-- TODO: adjust folder and file names below to match the final repository layout -->

| Section in [1] | System | Folder | Reference level of theory | Size of data set | Representation |
|---|---|---|---|---|---|
| 3.1 | cAAA | *data/tripeptides/cAAA* | RI-MP2/def2-SVP | 12 500 | PhysNet (Asparagus) |
| 3.1 | AFA | *data/tripeptides/AFA* | RI-MP2/def2-SVP | 25 000 | PhysNet (Asparagus) |
| 3.1 | AMA | *data/tripeptides/AMA* | RI-MP2/def2-SVP | 30 000 | PhysNet (Asparagus) |
| 3.2 | Menshutkin reaction | *data/menshutkin* | B3LYP/def2-SVPD → TL to RI-MP2/aug-cc-pVTZ | 14 800 | PhysNet |
| 3.2 | O + O<sub>2</sub> | *data/o3* | MRCI+Q/aug-cc-pVQZ | – | RKHS |
| 3.3 | (acetone)<sub>n</sub> clusters | *data/acetone* | DLPNO-MP2 (ORCA) | 2 000 monomers, 19 000 dimers, 100 trimers | PhysNet |
| 3.4 | CF<sub>n</sub>H<sub>3-n</sub>CHOO | *data/criegee_cf* | – | 1 000 per species | PhysNet |
| 3.5 | syn-CH<sub>3</sub>CHOO | *data/criegee_mixed* | MP2 + CCSD(T) / CASPT2 (TL, ~20 % high level) | – | PhysNet |

# Installations & Dependencies

The following installation steps were tested on a Ubuntu 20.04 workstation and using
Conda 23.7.2 (see https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html).
The installation of the dependencies (excluding the installation of Miniconda) takes
less than 5 min.

a) If not installed already, install Miniconda on your machine (see https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html)

b) Create an environment named (e.g.) physnet_env, install Python 3.6:

    conda create --name physnet_env python=3.6

   Activate it:

    conda activate physnet_env

    (deactivating it by typing: conda deactivate)

c) With activated environment, all dependencies can be installed.

    pip install ase==3.19.1
    pip install tensorflow==1.12
    pip install tensorflow_estimator

d) The tripeptide models (cAAA, AFA, AMA) were trained with Asparagus [3], which is PyTorch based
and requires a separate, more recent Python environment:

    conda create --name asparagus_env python=3.10
    conda activate asparagus_env
    git clone https://github.com/MMunibas/Asparagus.git
    cd Asparagus
    pip install -e .

<!-- TODO: confirm tested versions for Asparagus / RKHS code -->

# Data Sets and Potential Energy Surfaces

### Data sets for conformational sampling (tripeptides)

Reference structures for cAAA, AFA and AMA were generated from MD simulations in the gas phase
and in water (TIP3P) using the CHARMM36m force field. Additional structures were obtained from
simulations with softened X–H bonds (C–H, N–H, O–H), and, for AMA, from normal mode sampling (NMS)
at 1000 K to cover longer heavy atom–hydrogen separations. For AFA and AMA, replica exchange
simulations provided further samples in local minima of the Ramachandran map. All reference
energies, forces and dipole moments were computed at the RI-MP2/def2-SVP level of theory.
Models were trained on the full data set (S-full), 75 % (S-75) and 50 % (S-50) of the data, as
well as on individual regions of the Ramachandran map (PPII, β, α<sub>R</sub>) to probe transferability.

### Data sets for chemical reactions

*Menshutkin reaction (PhysNet).* 14 800 structures were generated from NMS at 300, 500, 700 and
1000 K for the monomers, the dimer and along the reaction path. Base models were trained at the
B3LYP/def2-SVPD level of theory with a ladder of radial cutoffs (r<sub>c</sub> = 6, 8, 8\*, 10 and 14 Å;
model 8\* uses a 16–20 Å electrostatic taper) and then transfer learned (TL) to the
RI-MP2/aug-cc-pVTZ level. Only the r<sub>c</sub> = 14 Å models reach the solvent-separated ion pair
in acetonitrile.

*O + O<sub>2</sub> (RKHS).* Ab initio energies at the MRCI+Q/aug-cc-pVQZ level of theory are provided
both as the full set and as the energy-restricted subset that removes the unphysical oscillations
in the long-range region, together with the off-grid points used for validation.

### Data sets for condensed phase simulations

Interaction energies of (acetone)<sub>n</sub> clusters (n = 3–20, 100 structures per size) were computed
explicitly at the DLPNO-MP2 level and compared with a "Hartree–Fock plus correlation"
decomposition [ΔE<sub>HF</sub>(n) + ΔE<sub>corr</sub>(1+2)]. The two-body ML-PES [12] was trained on 2 000 monomer
and 19 000 dimer energies; the ML-PES [123] additionally includes 100 trimer interaction energies.

### Data sets across chemical space

For the anti-Criegee intermediates CH<sub>3</sub>CHOO, CFH<sub>2</sub>CHOO, CF<sub>2</sub>HCHOO and CF<sub>3</sub>CHOO,
structures were selected from a pool of 4 000 structures per species sampled with GFN2-xTB MD
simulations using ASE [4]. Two mixed data sets are provided: 1 000 structures for every species,
and 1 000 structures for each "pure" (CH<sub>3</sub>CHOO, CF<sub>3</sub>CHOO) plus 100 structures for each
"mixed" (CFH<sub>2</sub>CHOO, CF<sub>2</sub>HCHOO) species.

### Hybrid data sets and mixed electronic structure

For the unimolecular decomposition of syn-CH<sub>3</sub>CHOO an MP2-based data set is augmented by
transfer learning, with about 20 % of the configurations recomputed at a higher level. The O–O
distance selects the method: configurations with r<sub>OO</sub> ≤ 2 Å are computed at the CCSD(T) level,
those with r<sub>OO</sub> > 2 Å with CASPT2.

# Examples

### Evaluations in Python/ASE

Most Python scripts that are used to evaluate the PhysNet PESs make use of the atomic simulation
environment (ASE) [4] and are written in Python. It is important to get used to ASE, which has very
good tutorials online (https://wiki.fysik.dtu.dk/ase/tutorials/tutorials.html#ase).
Scripts on how to use the PESs that have been used throughout the evaluation of Reference [1] are
given in the *evaluation* folder. These can for example be used to

<!-- TODO: replace script and file names with those in the repository -->

- predict the energy of a given structure in .xyz format (predict_mol.py)

      ./predict_mol.py -i structure.xyz

- optimize a given structure in .xyz format (optimize.py)

      ./optimize.py -i structure.xyz -o opt_structure.xyz --fmax 0.000005

- calculate the harmonic frequencies of an optimized molecule (NN_NM.py)

      ./NN_NM.py -i opt_structure.xyz

- run a short MD simulation with an ML-PES (run_md.py)

      ./run_md.py -i structure.xyz -T 300 --steps 10000

### Loading the data sets

The reference data are stored in NumPy *.npz* format and can be loaded directly, e.g.

    import numpy as np
    data = np.load("data/tripeptides/AMA/ama_rimp2_def2svp.npz")
    print(data.files)   # e.g. R (positions), Z (nuclear charges), E (energies), F (forces), D (dipoles), Q (total charge), N (number of atoms)

# How to cite
When using PhysNet, Asparagus or the data sets and PESs from this repository, please cite the
following papers:

#### For PhysNet:
Oliver T. Unke and Markus Meuwly "PhysNet: A Neural Network for Predicting Energies,
Forces, Dipole Moments, and Partial Charges", J. Chem. Theory Comput., 2019,
15, 6, 3678–3693

#### For Asparagus:
Kai Töpfer, Luis Itza Vazquez-Salazar and Markus Meuwly "Asparagus: A Toolkit for Autonomous,
User-Guided Construction of Machine-Learned Potential Energy Surfaces", Comput. Phys. Commun.,
2025, 308, 109446

#### For the data sets:
Andreichev, Valerii, Sena Aydin, Kham Lek Chaton, Mitradip Das, Anisha Gupta, Raidel Martin-Barrios,
Cangtao Yin, and Markus Meuwly. "On Data Sets for Machine-Learned Energy Functions." arXiv preprint
arXiv:2612.09861 (2026). https://arxiv.org/abs/2612.09861

    @article{andreichev2026datasets,
      title   = {On Data Sets for Machine-Learned Energy Functions},
      author  = {Andreichev, Valerii and Aydin, Sena and Chaton, Kham Lek and Das, Mitradip and
                 Gupta, Anisha and Martin-Barrios, Raidel and Yin, Cangtao and Meuwly, Markus},
      journal = {arXiv preprint arXiv:2612.09861},
      year    = {2026},
      url     = {https://arxiv.org/abs/2612.09861}
    }

# References
[1] Andreichev, Valerii, et al. "On Data Sets for Machine-Learned Energy Functions." arXiv preprint arXiv:2612.09861 (2026). https://arxiv.org/abs/2612.09861

[2] Oliver T. Unke, and Markus Meuwly "PhysNet: A Neural Network for Predicting Energies, Forces, Dipole Moments, and Partial Charges" J. Chem. Theory Comput. 2019, 15, 6, 3678–3693

[3] Kai Töpfer, Luis Itza Vazquez-Salazar, and Markus Meuwly "Asparagus: A Toolkit for Autonomous, User-Guided Construction of Machine-Learned Potential Energy Surfaces" Comput. Phys. Commun. 2025, 308, 109446

[4] Ask Hjorth Larsen et al, "The atomic simulation environment—a Python library for working with atoms", 2017, J. Phys.: Condens. Matter, 29, 273002, DOI 10.1088/1361-648X/aa680e

[5] Silvan Käser, Eric D. Boittier, Meenu Upadhyay, and Markus Meuwly "Transfer Learning to CCSD(T): Accurate Anharmonic Frequencies from Machine Learning Models" J. Chem. Theory Comput. 2021, 17, 3687–3699

# Acknowledgment

Financial support from the Swiss National Science Foundation through grants 200020_219779 and
200021_215088 and from the University of Basel is gratefully acknowledged.

# License

This project is licensed under the MIT License – see the [LICENSE](LICENSE) file for details.

# Contact

If you have any questions about the codes or data feel free to contact Valerii Andreichev (valerii.andreichev@unibas.ch) or Prof. Markus Meuwly (m.meuwly@unibas.ch)
