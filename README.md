# Effective properties of two-phase microstructures with pixel-based FEM

How stiff or how conductive is a material made of two phases? The volume fraction gives a first answer, but the way the phases are arranged matters too. I wanted to see how much it matters, so I wrote a small finite element code that takes an image of a microstructure, treats every pixel as an element, and computes the effective property of the whole image.

I started with heat conduction (one unknown per node), then extended the same code to linear elasticity (two unknowns per node).

Everything here is written in plain NumPy/SciPy, without an FEM library, because the point was to understand each step: element matrices, assembly, boundary conditions and post-processing.

## Notebooks

| Notebook | What it does |
|---|---|
| `00_fem_1d_layered_bar` | 1D FEM for a layered bar. Checked against the series (harmonic mean) formula. |
| `01_microstructure_generator` | Synthetic microstructures: Gaussian-filtered random noise, thresholded to get an exact volume fraction. `sigma` sets the feature size. Also works for more than two phases. |
| `02_fem_2d_keff` | 2D pixel FEM with bilinear square elements. Hot left edge, cold right edge, insulated top and bottom. k_eff comes from the total heat flowing in. |
| `03_bounds_comparison` | 200 microstructures (128 x 128, k_B/k_A = 10, f from 0.1 to 0.9, sigma = 2, 4, 8 px), compared with the Voigt, Reuss and 2D Hashin–Shtrikman bounds. |
| `04_ml_keff` | Predicting k_eff from microstructure descriptors (volume fraction, interface density, percolation, two-point correlation) with linear regression and a random forest. |
| `05_fem_2d_elasticity` | Same images, plane-stress elasticity. Uniaxial tension test, effective Young's modulus, and the local stress field. |

Each notebook opens in Colab from the badge at the top.

![microstructures](figures/microstructures.png)
*Examples from the generator: rows are feature size (sigma), columns are volume fraction of the black phase.*

## Checking the code

Before trusting any results I ran cases where the exact answer is known.

| Case | FEM | Exact |
|---|---|---|
| 1D bar, two layers (k = 2, 1) | 1.3333 | 4/3 |
| 2D uniform material | 0.99999999999999 | 1 |
| Stripes parallel to heat flow (k = 1, 10) | 5.4999999999999 | 5.5 (Voigt) |
| Stripes across heat flow | 1.8181818181819 | 1.818 (Reuss) |
| Elasticity, uniform | 1.0000000000000 | 1 |
| Elasticity, stripes parallel to load | 5.5000000000000 | 5.5 (Voigt) |
| Elasticity, stripes across load, nu = 0 | 1.8181818181819 | 1.818 (Reuss) |

For the elastic stripes across the load, the answer is only exactly Reuss when nu = 0. With nu = 0.3 I get 1.93, because the stiff and soft layers try to contract sideways by different amounts and the interfaces don't let them. This was a useful surprise: something that is exact for a scalar problem stops being exact once the unknown is a vector.

For the 8x8 elasticity element matrix I also checked that it is symmetric and has exactly three zero eigenvalues (two rigid translations and one rotation).

## Results: conductivity

![k_eff vs volume fraction](figures/keff_bounds.png)

- All 200 samples lie between the Voigt and Reuss bounds.
- 199 of 200 lie inside the Hashin–Shtrikman bounds. The one outside (sample 24: sigma = 8 px, f = 0.20) is 0.4 % below the lower bound. My explanation is that HS bounds are for an infinite, statistically isotropic material, while I compute the *apparent* conductivity of one 128 x 128 window with insulated sides. With large features (sigma = 8) there are only a few blobs in the window, so one sample can be noticeably anisotropic.
- All three feature sizes follow the same curve. At this contrast (10:1), volume fraction explains most of k_eff. The sigma = 8 points scatter more, as expected with fewer features per window.
- The data cross sqrt(k_A k_B) = 3.16 close to f = 0.5. That matches the exact 2D result for a statistically symmetric two-phase material (Keller–Dykhne), which is a nice independent check.

## Results: ML

Five-fold cross-validation on the 200 samples:

| Features | Model | R² | MAE |
|---|---|---|---|
| volume fraction only | linear | 0.937 | 0.397 |
| volume fraction only | random forest | 0.984 | 0.170 |
| all descriptors | linear | 0.991 | 0.133 |
| all descriptors | random forest | 0.985 | 0.161 |

A harder test: train on sigma = 2 and 4, test on sigma = 8 (a feature size the model has not seen). R² drops to 0.90–0.96.

![parity plots](figures/ml_parity.png)

How I read these numbers:
- A random forest with only the volume fraction already reaches R² = 0.984, and in the full model the volume fraction carries 99 % of the feature importance.
- The linear model does improve a lot with the extra descriptors. But the left plot shows that k_eff(f) is simply curved, and the percolation flags and correlation terms seem to help the linear model mainly by bending the line, not by adding much new information about morphology.
- So for these microstructures and this contrast, morphology is a small correction. I expect it to matter more at higher contrast and near the percolation threshold. I haven't tested that yet.
- 200 samples from one generator is a small and narrow dataset, so I wouldn't trust these models on real micrographs.

## Results: elasticity

Same images, E_B/E_A = 10, nu = 0.3 in both phases, plane stress, 1 % applied strain.

![elastic stress](figures/elastic_stress.png)
*Left: microstructure with 30 % stiff phase. Middle: von Mises stress divided by the applied (macroscopic) stress. Right: histogram split by phase.*

- The stiff phase carries much more of the load: on average its von Mises stress is 1.78 times the macroscopic stress, against 0.74 times for the soft phase. The highest stresses sit where stiff regions nearly touch along the loading direction.
- For the same image and the same 10:1 contrast, E_eff comes out about 13 % lower than k_eff. Setting nu = 0 doesn't remove the gap (2.86 vs 3.39 at f = 0.5), so it isn't mainly a Poisson effect. My current guess is that the soft phase can also deform in shear around the stiff regions, which has no counterpart in the scalar heat problem. I'm still working this out.

![E_eff](figures/elastic_modulus.png)

## Limitations

- **Apparent, not effective, properties.** I use fixed temperatures or displacements on two edges and free or insulated edges elsewhere. Periodic boundary conditions, as used in image-based FE homogenisation, would be more correct, and are the next thing I want to add.
- **2D only, linear only.** There's no plasticity, damage or interface debonding.
- **Sample-to-sample scatter.** A single f = 0.5 image (sigma = 5) gives 3.41 instead of 3.16. One 128 x 128 window isn't a representative volume for the larger feature sizes, and I haven't yet measured how the scatter shrinks with window size.
- **Synthetic microstructures only.** Nothing here has been compared with measured data.

## Next steps

1. Periodic boundary conditions, and a study of how the scatter shrinks as the window size grows.
2. Adding a heat source instead of a steady state scenario.
3. Run on real 2D micrographs, e.g. a segmented dual-phase steel image.
4. Plane strain and different nu in each phase.
5. A small elastoplastic model, to see how the stress partitioning changes after the soft phase yields.

## Running it

Open any notebook in Colab, or locally with Python 3 and `numpy`, `scipy`, `matplotlib`, `pandas`, `scikit-learn`. Notebooks 03–05 each take about a minute.

## How this was made

I wrote notebooks 00–04 while learning FEM, using an AI assistant to explain concepts and help debug. The elasticity notebook (05) was written with more help from the assistant, and I went through it line by line.

Nikunj Loya, BSc Materials Science and Engineering, IISc Bengaluru

