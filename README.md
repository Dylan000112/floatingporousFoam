<p align="center">
  <img src="./doc/readme/banner.svg" width="100%" alt="FloatingPorousFoam · OpenFOAM v2206 · Waves, currents and floating porous structures">
</p>

<p align="center">
  <a href="#features">Features</a> &nbsp; · &nbsp;
  <a href="#installation">Installation</a> &nbsp; · &nbsp;
  <a href="#tutorials">Tutorials</a> &nbsp; · &nbsp;
  <a href="#experimental-data">Experimental data</a> &nbsp; · &nbsp;
  <a href="#publications">Publications</a>
</p>

**FloatingPorousFoam** uses OpenFOAM to simulate wave and current loads on porous structures and predict their motion. Applications include floating breakwaters, aquaculture cages, permeable barriers and porous membranes.

## Features

<table width="100%">
  <tr>
    <td width="33%" align="center" valign="top">
      <img src="./doc/readme/waves.svg" width="264" alt=""><br>
      <strong>Waves &amp; currents</strong><br>
      Wave generation with olaFlow
    </td>
    <td width="33%" align="center" valign="top">
      <img src="./doc/readme/pores.svg" width="264" alt=""><br>
      <strong>Porous flow</strong><br>
      Volume averaging and LES
    </td>
    <td width="33%" align="center" valign="top">
      <img src="./doc/readme/motion.svg" width="264" alt=""><br>
      <strong>Body motion</strong><br>
      Six degrees of freedom
    </td>
  </tr>
  <tr>
    <td width="33%" align="center" valign="top">
      <img src="./doc/readme/mesh.svg" width="264" alt=""><br>
      <strong>Moving meshes</strong><br>
      Deforming and overset grids
    </td>
    <td width="33%" align="center" valign="top">
      <img src="./doc/readme/mooring.svg" width="264" alt=""><br>
      <strong>Mooring</strong><br>
      Dynamic line forces
    </td>
    <td width="33%" align="center" valign="top">
      <img src="./doc/readme/mpi.svg" width="264" alt=""><br>
      <strong>Parallel runs</strong><br>
      MPI domain decomposition
    </td>
  </tr>
</table>

## Installation

| Dependency | Version | Purpose |
| --- | --- | --- |
| [OpenFOAM](https://www.openfoam.com/) | `v2206` | Tested build environment |
| [olaFlow](https://github.com/phicau/olaFlow) | Latest | Wave generation and absorption |
| [foamMooring](https://gitlab.com/hfchen20/foamMooring) | `master` | Required only for moored cases |

With the OpenFOAM environment loaded, clone the repository and build the libraries and solvers.

```bash
cd "$WM_PROJECT_USER_DIR"
git clone https://github.com/Dylan000112/floatingporousFoam.git
cd floatingporousFoam
./Allwmake
```

For a manual installation, copy the source folder into `$WM_PROJECT_USER_DIR` and run `./Allwmake` inside it. To clean a previous build, run `./Allwclean` before rebuilding.

## Tutorials

The 2D breakwater cases use a volume-averaged force model. Use the 3D pore-resolved case to study velocity and turbulent dissipation between individual spheres.

| Case | Examples |
| --- | --- |
| Floating breakwater · 2D | [Mesh deformation](./tutorials/PFB_2D_DeformationMesh/) · [Overset mesh](./tutorials/PFB_2D_OversetMesh/) · [Mooring](./tutorials/PFB_2D_Mooring/) |
| Irregular waves · 3D | [Mesh deformation](./tutorials/Irregular_wave_3D_DeformationMesh/) · [Overset mesh](./tutorials/Irregular_wave_3D_OversetMesh/) |
| Pore-scale flow · 3D | [Resolved LES](./tutorials/PFB_3D_Resolved_LES/) |
| Validation | [Force balance](./tutorials/Force_validation%28channel%29/) · [Empty flume](./tutorials/WC_EmptyFlume_3D/) |

Each [tutorial](./tutorials/) includes a `runCase` script. Check the processor count and use a fresh copy, as some scripts call `cleanCase` first.

<details>
<summary><strong>Mesh configuration</strong> · Libraries for <code>system/controlDict</code></summary>

For overset tutorials, edit `background/system/controlDict`. For deforming meshes, edit `system/controlDict` in the case directory.

**Deforming mesh**

```cpp
libs
(
    "libporoussixDoFRigidBodyMotion.so"
);
```

**Overset mesh**

```cpp
libs
(
    "liboversetPadding.so"
    "libporoussixDoFRigidBodyMotion.so"
);
```

</details>

For a prepared moving-mesh case, run the solver from the case directory.

```bash
porousolaDyMFlow
```

<details>
<summary><strong>Simulation examples</strong> · Moored structure and pore-resolved sphere array</summary>

<p align="center">
  <img src="./doc/DeformationMesh_Mooring.png" alt="Velocity magnitude around a moored porous structure" width="53%">
  <img src="./doc/Resolved.png" alt="Velocity magnitude around a pore-resolved sphere array" width="43%">
</p>

</details>

## Experimental data

| Dataset | Experiments | Tests | Download (ZIP) |
| --- | --- | ---: | --- |
| [POF1 (2024)](https://github.com/Dylan000112/floatingporousFoam/releases/tag/POF1) | Towing, fixed, free-floating and taut-moored tests | 23 | [Data](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF1/Experimental_data.zip) · [Videos](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF1/Experimental_videos.zip) |
| [POF2 (2026)](https://github.com/Dylan000112/floatingporousFoam/releases/tag/POF2) | Rectangular and π-shaped floating breakwaters | 38 | [Data](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF2/Experimental_data.zip) · [Videos](https://github.com/Dylan000112/floatingporousFoam/releases/download/POF2/Experimental_videos.zip) |

Use the test IDs below to locate the data folders and available videos. Each tab-separated measurement file has its own time column (`time_s`, in seconds). Column headings include units.

<details>
<summary><strong>POF1</strong> · Forces and motions of sphere arrays · 23 tests</summary>

The dataset covers towing in still water and regular wave tests with fixed, freely floating and taut-moored models.

- `Force.txt` — Streamwise force in towing tests and horizontal and vertical forces in fixed-model wave tests (N).
- `WG.txt` — Surface elevation (m) at WG1–WG4, located 6.0, 6.3, 16.0 and 16.3 m from the wavemaker end, respectively.
- `Motion_2DOF.txt` — Surge and heave (m).
- `Motion_3DOF.txt` — Surge and heave (m) and pitch (degrees).
- `Mooring_Force.txt` — Mooring force (N).

**Test conditions**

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

<details>
<summary><strong>POF2</strong> · Wave attenuation and heave · 38 tests</summary>

Two pile-guided breakwaters were tested in regular waves with only heave allowed. Model A has a rectangular cross-section and Model B a π-shaped cross-section.

- `Motion_1DOF.txt` — Heave (m) measured by tracking a marker on the model in the videos.
- `WG.txt` — Surface elevation (m) at WG1–WG6. Estimated gauge positions relative to the breakwater centre are −2.30, −2.00, −1.50, +2.00, +2.30 and +2.80 m, respectively, with positive values downstream.

**Test conditions**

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

## Publications

If you use the solver or experimental data, please cite the relevant study.

**[Numerical modeling of wave interaction with a porous floating structure consisting of uniform spheres](https://doi.org/10.1063/5.0222161)**  
Dong, Y., Tan, W., Chen, H. & Yuan, J. (2024). *Physics of Fluids*, **36** (8), 087133.

**[Wave attenuation mechanism and geometry optimization of a π-shaped porous floating breakwater: A numerical study](https://doi.org/10.1063/5.0324644)**  
Dong, Y., Dai, J., Pan, Y. & Yuan, J. (2026). *Physics of Fluids*, **38** (5), 055140.

<details>
<summary><strong>BibTeX</strong> · Both articles</summary>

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

</details>

## Acknowledgements

This project builds on [OpenFOAM](https://www.openfoam.com/), [olaFlow](https://github.com/phicau/olaFlow) by Higuera et al. and [foamMooring](https://gitlab.com/hfchen20/foamMooring) by Haifei Chen.
