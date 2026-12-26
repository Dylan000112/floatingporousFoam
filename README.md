# FloatingPorousFoam

![OpenFOAM Version](https://img.shields.io/badge/OpenFOAM-v2206-blueviolet.svg)
![Status](https://img.shields.io/badge/Maintenance-Active-green.svg)

<p align="center">
  <img src="./doc/DeformationMesh_Mooring.png" alt="Moored Floating Porous Structure" width="45%">
  <img src="./doc/Resolved.png" alt="Fully Resolved Porous Structure" width="45%">
</p>

<p align="center">
  <b>A specialized OpenFOAM library for simulating the interaction between waves, currents, and floating porous structures.</b>
</p>



---

## 📋 Table of Contents
- [Description](#-description)
- [Features](#-features)
- [Prerequisites](#-prerequisites)
- [Installation](#-installation)
- [Usage & Configuration](#-usage--configuration)
- [Experimental Data](#-experimental-data)
- [Publications](#-publications)
- [Acknowledgements](#-acknowledgements)

---

## 📖 Description

**FloatingporousFoam** is an open-source solver developed to address the complex hydrodynamics of porous structures in marine environments. It extends the capabilities of standard OpenFOAM solvers to handle porous structure motion, high-fidelity flow resolution, and coupling with mooring dynamics.

This library is particularly useful for **coastal engineering applications**, such as:
*   Floating porous breakwaters
*   Aquaculture cages
*   Permeable marine barriers
*   Porous membranes

---


## ✨ Features

<table align="center">
  <tr>
    <td align="center" width="33%">
      <img src="./doc/Fig/WC.png" alt="Wave-current coupling" width="250"><br>
      <br><b>Wave-current coupling</b>
    </td>
    <td align="center" width="33%">
      <img src="./doc/Fig/Porous.png" alt="Porous media dynamics" width="250"><br>
      <br><b>Porous media dynamics</b>
    </td>
    <td align="center" width="33%">
      <img src="./doc/Fig/6DoF.png" alt="Rigid body 6DoF" width="250"><br>
      <br><b>Rigid body 6DoF</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="33%">
      <img src="./doc/Fig/MPI.png" alt="High performance" width="250"><br>
      <br><b>High performance</b>
    </td>
    <td align="center" width="33%">
      <img src="./doc/Fig/Mooring.png" alt="Mooring system" width="250"><br>
      <br><b>Mooring system</b>
    </td>
    <td align="center" width="33%">
      <img src="./doc/Fig/Overset.png" alt="Dynamic/overset mesh" width="250"><br>
      <br><b>Dynamic/overset mesh</b>
    </td>
  </tr>
</table>

* **Porous Structure Motion**: Simulation of 6-DoF porous body kinematics under wave and current loads.
* **Versatile Mesh Adapters**: Support for **Dynamic Mesh** and **Overset Mesh** topologies to handle large-amplitude body motions.
* **Mooring System Coupling**: Integration with `foamMooring` for transient dynamic restoring force computation.
* **MPI Parallel Acceleration**: Distributed computing architecture design for large-scale hydrodynamic mesh simulations.
* **Internal Flow & Dissipation Mapping**: Resolution of intra-pore velocity fields and quantification of turbulent energy dissipation.
* **Fully Resolved Models**: Pore-scale simulation of flow through and around explicit porous skeleton geometries.
---


## 🛠 Prerequisites

Before installing, ensure the following libraries are present in your environment.

| Dependency | Version | Link | Notes |
| :--- | :--- | :--- | :--- |
| **OpenFOAM** | `v2206` | [OpenFOAM.com](https://www.openfoam.com/) | **Strictly tested on v2206**. |
| **olaFlow** | Latest | [GitHub](https://github.com/phicau/olaFlow) | Required for wave generation/absorption. |
| **foamMooring**| Master | [GitLab](https://gitlab.com/hfchen20/foamMooring) | Required only for moored cases. |

---

## 🚀 Installation

### 1. Download Source Code
Clone this repository or copy the source folder to your OpenFOAM user directory (`$WM_PROJECT_USER_DIR`).

```bash
# Option A: Git Clone (Recommended)
cd $WM_PROJECT_USER_DIR
git clone https://github.com/Dylan000112/floatingporousFoam.git

# Option B: Manual Copy
cp -r floatingporousFoam $WM_PROJECT_USER_DIR/
```

### 2. Compile
Navigate to the directory and execute the make script.

```bash
cd $WM_PROJECT_USER_DIR/floatingporousFoam

# Clean previous builds (optional)
./Allwclean

# Compile library and solvers
./Allwmake
```

---

## 💻 Usage & Configuration

### 1. ControlDict Setup
You must load the appropriate libraries in `system/controlDict` depending on your simulation strategy.

#### A. For Dynamic Mesh Cases
Use this configuration for standard mesh deformation:
```cpp
libs
(
    "libporoussixDoFRigidBodyMotion.so"
);
```

#### B. For Overset Mesh Cases
Use this configuration when using overset (chimera) meshes:
```cpp
libs
(
    "liboversetPadding.so"
    "libporoussixDoFRigidBodyMotion.so"
);
```

### 2. Running the Solver
Run the simulation using the custom solver:

```bash
porousolaDyMFlow
```

---
## 🧪 Experimental Data

Experimental measurements and videos are available for two studies on the hydrodynamics of porous floating structures.

| Dataset | Experiments | Tests | Download |
| --- | --- | ---: | --- |
| [POF1 (2024)](https://github.com/Dylan000112/floatingporousFoam/releases/tag/POF1) | Towing and regular wave tests on fixed, freely floating and taut-moored structures | 23 | [Data](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF1/Experimental_data.zip) · [Videos](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF1/Experimental_videos.zip) |
| [POF2 (2026)](https://github.com/Dylan000112/floatingporousFoam/releases/tag/POF2) | Regular wave tests on rectangular and π-shaped porous floating breakwaters | 38 | [Data](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF2/Experimental_data.zip) · [Videos](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF2/Experimental_videos.zip) |

Use the test IDs below to locate the data folders and available videos. Each tab-separated measurement file has its own time column (`time_s`, in seconds). Column headings include units.

### POF1 – Hydrodynamic forces and motions of porous structures made of uniform spheres

The dataset covers towing in still water and regular wave tests with fixed, freely floating and taut-moored models.

- `Force.txt` — Streamwise force in towing tests and horizontal and vertical forces in fixed-model wave tests (N).
- `WG.txt` — Surface elevation (m) at WG1–WG4, located 6.0, 6.3, 16.0 and 16.3 m from the wavemaker end, respectively.
- `Motion_2DOF.txt` — Surge and heave (m).
- `Motion_3DOF.txt` — Surge and heave (m) and pitch (degrees).
- `Mooring_Force.txt` — Mooring force (N).

<details>
<summary>Test conditions (23 tests)</summary>

| Test ID | Series | Model | Depth (m) | Towing speed (m/s) | Wave period (s) | Incident wave height (m) |
| --- | --- | :---: | ---: | ---: | ---: | ---: |
| Tt1 | Towing | A | 0.50 | 0.1 | — | — |
| Tt2 | Towing | A | 0.50 | 0.2 | — | — |
| Tt3 | Towing | A | 0.50 | 0.3 | — | — |
| Tt4 | Towing | A | 0.50 | 0.4 | — | — |
| Tt5 | Towing | A | 0.50 | 0.5 | — | — |
| Tt6 | Towing | A | 0.50 | 0.6 | — | — |
| Tt7 | Towing | A | 0.50 | 0.7 | — | — |
| Tt8 | Towing | A | 0.50 | 0.8 | — | — |
| Tt9 | Towing | A | 0.50 | 0.9 | — | — |
| Tt10 | Towing | A | 0.50 | 1.0 | — | — |
| Tw1 | Fixed in waves | A | 0.50 | — | 1.2 | 0.033 |
| Tw2 | Fixed in waves | A | 0.50 | — | 1.2 | 0.041 |
| Tw3 | Fixed in waves | A | 0.50 | — | 1.2 | 0.048 |
| Tw4 | Fixed in waves | A | 0.50 | — | 1.2 | 0.058 |
| Tw5 | Fixed in waves | A | 0.50 | — | 1.2 | 0.077 |
| Tw6 | Fixed in waves | A | 0.50 | — | 1.2 | 0.087 |
| Tf | Free floating | B | 0.64 | — | 1.2 | 0.056 |
| Tm1 | Taut mooring | B | 0.64 | — | 0.9 | 0.054 |
| Tm2 | Taut mooring | B | 0.64 | — | 1.0 | 0.058 |
| Tm3 | Taut mooring | B | 0.64 | — | 1.1 | 0.055 |
| Tm4 | Taut mooring | B | 0.64 | — | 1.2 | 0.057 |
| Tm5 | Taut mooring | B | 0.64 | — | 1.3 | 0.055 |
| Tm6 | Taut mooring | B | 0.64 | — | 1.4 | 0.060 |

</details>

### POF2 – Wave attenuation and heave of rectangular and π-shaped porous floating breakwaters

Two pile-guided breakwaters were tested in regular waves with only heave allowed. Model A has a rectangular cross-section and Model B a π-shaped cross-section.

- `Motion_1DOF.txt` — Heave (m) measured by tracking a marker on the model in the videos.
- `WG.txt` — Surface elevation (m) at WG1–WG6. Estimated gauge positions relative to the breakwater centre are −2.30, −2.00, −1.50, +2.00, +2.30 and +2.80 m, respectively, with positive values downstream.

<details>
<summary>Test conditions (38 tests)</summary>

Water depth was 0.60 m throughout. The RWT series varied wave period and the RWs series varied wave steepness.

| Test ID | Model | Estimated period (s) | Series wave steepness |
| --- | :---: | ---: | ---: |
| RWT_A01 | A | 1.00 | 0.030 |
| RWT_A02 | A | 1.00 | 0.030 |
| RWT_A03 | A | 1.10 | 0.030 |
| RWT_A04 | A | 1.10 | 0.030 |
| RWT_A05 | A | 1.10 | 0.030 |
| RWT_A06 | A | 1.30 | 0.030 |
| RWT_A07 | A | 1.40 | 0.030 |
| RWT_A08 | A | 1.50 | 0.030 |
| RWT_A09 | A | 1.50 | 0.030 |
| RWT_B01 | B | 1.05 | 0.030 |
| RWT_B02 | B | 1.05 | 0.030 |
| RWT_B03 | B | 1.10 | 0.030 |
| RWT_B04 | B | 1.12 | 0.030 |
| RWT_B05 | B | 1.15 | 0.030 |
| RWT_B06 | B | 1.15 | 0.030 |
| RWT_B07 | B | 1.18 | 0.030 |
| RWT_B08 | B | 1.25 | 0.030 |
| RWT_B09 | B | 1.30 | 0.030 |
| RWT_B10 | B | 1.35 | 0.030 |
| RWT_B11 | B | 1.45 | 0.030 |
| RWT_B12 | B | 1.22 | 0.030 |
| RWs_A01–RWs_A09 | A | 1.20 | 0.023–0.050 |
| RWs_B01–RWs_B08 | B | 1.20 | 0.023–0.050 |

</details>

---

## 📚 Publications

If you use this code or methodology in your research, please consider citing our work:

* **Dong, Y.**, Tan, W., Chen, H., & Yuan, J. (2024). Numerical modeling of wave interaction with a porous floating structure consisting of uniform spheres. *Physics of Fluids*, 36(8), 087133. [![DOI](https://img.shields.io/badge/DOI-10.1063%2F5.0222161-blue.svg)](https://doi.org/10.1063/5.0222161)

* **Dong, Y.**, Dai, J., Pan, Y., & Yuan, J. (2026). Wave attenuation mechanism and geometry optimization of a π-shaped porous floating breakwater: A numerical study. *Physics of Fluids*, 38(5), 055140. [![DOI](https://img.shields.io/badge/DOI-10.1063%2F5.0324644-blue.svg)](https://doi.org/10.1063/5.0324644)


BibTeX Citation:

```bibtex
@article{Dong2024,
  author = {Dong, Yiyong and Tan, Weikai and Chen, Hao and Yuan, Jing},
  title = {Numerical modeling of wave interaction with a porous floating structure consisting of uniform spheres},
  journal = {Physics of Fluids},
  volume = {36},
  number = {8},
  pages = {087133},
  year = {2024},
  doi = {10.1063/5.0222161}
}

@article{Dong2026,
  author = {Dong, Yiyong and Dai, Jingfeng and Pan, Yingwang and Yuan, Jing},
  title = {Wave attenuation mechanism and geometry optimization of a $\pi$-shaped porous floating breakwater: A numerical study},
  journal = {Physics of Fluids},
  volume = {38},
  number = {5},
  pages = {055140},
  year = {2026},
  doi = {10.1063/5.0324644}
}
```
---

## 👏 Acknowledgements

*   **[OpenFOAM](https://openfoam.org/)**: The open source CFD toolbox.
*   **[olaFlow](https://github.com/phicau/olaFlow)**: Developed by *Higuera et al.* for simulating wave and porous structure interactions.
*   **[foamMooring](https://gitlab.com/hfchen20/foamMooring/-/tree/master/)**: Developed by *Haifei Chen* for mooring restraints in OpenFOAM.

---

<p align="right">(<a href="#top">back to top</a>)</p>
