# bench_lpbf_recoating — Metal LPBF Powder-Bed Recoating Validation

Replicates two primary open-access experimental studies of metal Laser Powder Bed Fusion (LPBF) blade recoating:

1. **Escano et al. (2018)**, *"Revealing particle-scale powder spreading dynamics in powder-bed-based additive manufacturing process by high-speed x-ray imaging"*, *Scientific Reports* **8**:15079, DOI `10.1038/s41598-018-33376-0` (CC BY 4.0).
   - **Feedstock:** Gas-atomized 316L stainless steel ($\rho = 7990\text{ kg/m}^3$) with two particle size distributions: coarse ($\bar{d} = 67\,\mu\text{m}$, Fig. 1b) and fine ($\bar{d} = 23\,\mu\text{m}$, Fig. 1c).
   - **Apparatus & operating point:** Flat-front rigid 6061 aluminum recoater blade translating at $v_{\text{blade}} = 11.5\text{ mm/s}$ over a flat aluminum substrate ($\mu_{\text{Al}} = 0.25$, measured in Fig. 8) between high-density graphite confinement walls ($\mu_{\text{gr}} = 0.18$, measured in Fig. 8), bed length $5\text{ mm}$, width $1.0\text{ mm}$, layer gap $80\text{–}160\,\mu\text{m}$.
   - **Quantitative targets:**
     - Dynamic angle of repose $\alpha$ (Fig. 3): $36^\circ \pm 2^\circ$ ($67\,\mu\text{m}$) vs $45^\circ \pm 4^\circ$ ($23\,\mu\text{m}$).
     - Slope surface roughness $R_a$ (Fig. 4): $38 \pm 11\,\mu\text{m}$ ($R_a/\bar{d} = 0.57$) for $67\,\mu\text{m}$ vs $20 \pm 6\,\mu\text{m}$ ($R_a/\bar{d} = 0.87$) for $23\,\mu\text{m}$.
     - Slope surface flow speed (Fig. 5): $77 \pm 7\text{ mm/s}$ ($67\,\mu\text{m}$) vs $50 \pm 14\text{ mm/s}$ ($23\,\mu\text{m}$).
     - Powder cluster / wavefront speed on the $67\,\mu\text{m}$ slope (Fig. 6): $73 \pm 23\text{ mm/s}$ (soft cluster A) and $67 \pm 15\text{ mm/s}$ (hard cluster B).

2. **Whiting et al. (2023)**, *"Powder Spreading Testbed for Studying the Powder Spreading Process in Powder Bed Fusion Machines"*, **NIST AMS 100-56**, DOI `10.6028/NIST.AMS.100-56`.
   - **Operating point (Section 3):** Stainless steel feedstock ($D_{50} = 38.4\,\mu\text{m}$), rigid recoater blade at $v_{\text{blade}} = 60\text{ mm/s}$, $40\,\mu\text{m}$ nominal gap over a rough previously-spread powder layer (plus a $100\,\mu\text{m}$ comparison gap over a smooth baseplate for Section 4 layer-packing and PSD-shift characterization).
   - **Diagnostics:** Lab-frame and blade-frame 2D velocity vector fields (Figs. 10–11), spread-layer solid fraction $\phi_{\text{layer}}$, and gap-driven PSD shift (Section 4).

## Contact Model & Geometry

- **Contact law:** Hertz–Mindlin (`contact_model = "hertz"`, softened $E_{\text{DEM}} = 10^7\text{ Pa}$, $\nu = 0.30$, $e = 0.50$, $\mu_{\text{pp}} = 0.50$), full hysteretic JKR adhesion (`adhesion_model = "jkr_full"`, $\gamma = 1.0 \times 10^{-4}\text{ J/m}^2$ giving gravitational Bond number $\text{Bo}_g \approx 0.64$ at $67\,\mu\text{m}$ and $\text{Bo}_g \approx 5.4$ at $23\,\mu\text{m}$ with a single material parameter), and Ai et al. (2011) Type-C rolling resistance (`rolling_model = "type_c"`, $\mu_r = 0.05$, $\eta_r = 0.30$).
- **Blade geometry:** C¹-smooth rigid flat-front blade composed of a vertical front plane (`blade_front`), horizontal bottom plane (`blade_bottom`), and tangent leading-edge cylinder (`blade_edge`).
- **Domain width:** Full 1:1 $1.0\text{ mm}$ graphite-walled channel for `escano_67um` ($N = 4500$); periodic $y$-slices of width $\ge 9.5 \bar{d}$ for `escano_23um` ($W_y = 0.22\text{ mm}$, $N = 5500$) and `nist_pst_*` ($W_y = 0.40\text{ mm}$, $N_{\text{free}} = 4200$).

## How to Run

```bash
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py            # smoke gate
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py generate   # generate CSVs + TOMLs
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py run        # build + run all cases
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py graph      # analyze, gate, plot
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py full       # full campaign
```
