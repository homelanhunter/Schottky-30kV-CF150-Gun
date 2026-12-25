# Schottky 12–30 kV Dual-Chamber Electron Gun (Flush 6" CF100 / Ø152.4 mm Cylinder)

Complete manufacturable 3D FreeCAD/STEP assembly (**31 color-coded parts** including 5-pin coaxial R30 HVFT, internal HV contacts, standard 6" CF100 OFHC gaskets, 32 flush M8 bolts, removable Ø0.80 mm differential aperture cartridge, split dry Condenser Lens, and flush removable 2.0 mm μ-metal clamshells), 2D axisymmetric HV electrostatics, **100,000-ray (344,068-segment) 3D relativistic MC BSE+SE 5-generation scattering audit**, relativistic electron optics (floating AIC Mode M1 + dry CL), and 3-node 6-species UHV + 3D TPMC conductance simulation suite.

## Key Engineering Highlights
- **Seamless Flush 6" CF100 Cylinder**: Uniform **Ø152.4 mm × 385.0 mm** (`≤ 400 mm`, exact 6.00" OD / DN100CF standard, inner chamber ID `140.0 mm`) with zero radial steps outside the 4 welded CF35 side ports.
- **HV Insulation (-12 to -30 kV, -40 kV Hi-Pot)**: 2D dielectric FVM verifies $E_{\max} = 3.21\text{ kV/mm}$ at -30 kV (`4.28 kV/mm` at -40 kV), corrugated 99.5% $\text{Al}_2\text{O}_3$ creepage `98 mm` (`0.57 kV/mm` avg), triple junctions `0.25 / 0.23 kV/mm`.
- **100,000-Ray 3D MC Scattering Audit**: 5-generation BSE+SE cascade (**344,068 segments**) confirms **0 hits** on main and inter-electrode ceramics (`95% CI < 3.0×10⁻⁵`) via double-turn S-labyrinth + dual Faraday cups.
- **UHV & ESD Conductance**: 45° V-chevron louver (`0.000000` direct LOS, `156.3 L/s N₂`) keeps Tip vacuum at **`1.55 × 10⁻¹⁰ Torr`** under 180 µA Mo Extractor ESD (`13×` better than DENKA 174C `< 2e-9 Torr` spec).
- **Drop-In Maintenance**: Pre-assembled HV gun cartridge (`Ø56.8 mm`) drops directly through the standard top **CF100** collar (`Ø100.0 mm` bore, `21.6 mm` radial clearance/side) sealed by standard CF100 OFHC copper gaskets and 16 flush counterbored M8 bolts.

## Quick Start
- **Interactive Multi-Physics Dashboard**: Open `results/Schottky_30kV_CF150_Gun_Simulator.html` directly in any browser (offline, zero dependencies), or download the portable ZIP from **GitHub Releases**.
- **3D Colored CAD Models** (`freecad/`):
  - `Schottky_30kV_CF150_Gun_Full.FCStd` / `.step` — Full 31-part colored assembly
  - `Schottky_30kV_CF150_Gun_Cutaway.FCStd` / `.step` — 270° cutaway showing all 5 HVFT pins, braze collars, gaskets & S-labyrinth
  - `Schottky_30kV_CF150_Gun_Exploded.FCStd` / `.step` — Step-by-step exploded assembly view
- **MolFlow+ 3D Vacuum Geometry**: Open `molflow/schottky_30kV_gun_dual_chamber.xml` in MolFlow+.
- **Documentation**: See [DESIGN_SPEC.md](DESIGN_SPEC.md) and [ASSEMBLY_GUIDE.md](ASSEMBLY_GUIDE.md).
