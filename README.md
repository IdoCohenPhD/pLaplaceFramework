# $p$ Homogeneous Spectra

Code repository for **["Introducing the p-Laplacian spectra"](https://doi.org/10.1016/j.sigpro.2019.107281)**
by [Ido Cohen](https://idocohen.co.il/) and [Guy Gilboa](https://guygilboa.net.technion.ac.il/),
Technion – Israel Institute of Technology. Published in *Signal Processing*, vol. 167, 107281, 2020.
[Download](https://github.com/IdoCohenPhD/pLaplaceFramework/archive/refs/heads/master.zip)

This MATLAB code implements a **spectral transform based on the $`p`$-Laplacian
gradient flow** with $`1 < p < 2`$. It extends the total-variation (TV) spectral
framework to a whole family of homogeneous operators. An image is decomposed
into spectral components $`\phi(t)`$. Each component is localized at a "scale"
$`t`$, the decomposition reconstructs the input perfectly, and it supports
spectral filtering: you can keep or remove ranges of scales.

<p align="center"><img src="images/inputs.png" width="600" /></p>
<p align="center"><em>The two test images: a zebra (<code>zebra_media_gmu.jpg</code>) and a brain scan (<code>T0_brain3.bmp</code>).</em></p>

---

## Method

**1. The $`p`$-Laplacian flow.** For an image $`f`$, normalized to zero mean and unit maximum, the code evolves

```math
u_t = \Delta_p u = \mathrm{div}\!\left(|\nabla u|^{p-2}\,\nabla u\right), \qquad u(0) = f,
```

with an explicit forward-Euler scheme. For $`1 < p < 2`$ the flow reaches its
steady state in finite time.

**2. Spectral components.** Let

```math
\alpha = \frac{1}{2-p}.
```

The spectral component at time $`t`$ is obtained by a fractional time derivative of order $`\alpha + 1`$:

```math
\phi(t) = \frac{t^{\alpha}}{\Gamma(\alpha+1)}\,\partial_t^{\,\alpha+1} u(t).
```

The fractional derivative is computed in the Fourier domain with the Grünwald–Letnikov (Euler) symbol

```math
\widehat{\partial_t^{\,\alpha+1}}[k] = \left(\frac{1 - e^{2\pi i k / N}}{\Delta t}\right)^{\alpha+1},
```

applied to a mirrored (even) extension of $`u(t)`$ to reduce boundary effects.

**3. Reconstruction.** The image is recovered by integrating all components:

```math
f = \int_0^{\infty} \phi(t)\, dt .
```

**4. Spectrum and filtering.** The spectrum is

```math
S(t) = \bigl|\langle \phi(t), f \rangle\bigr| ,
```

and a filtered image is obtained by integrating $`\phi(t)`$ over a band of scales:

```math
f_{[t_1, t_2]} = \int_{t_1}^{t_2} \phi(t)\, dt .
```

The scripts use four bands: $`0\%-1.5\%`$, $`1.5\%-7.5\%`$, $`7.5\%-20\%`$ and
$`20\%-100\%`$ of the maximal time.

For $`p \to 1`$ the transform approaches the TV spectral framework of Gilboa
(2014), where $`\alpha = 1`$. The $`p = 1.01`$ scripts approximate that case, and
`SpecTV_grayscale/` gives the exact TV version for comparison.

---

## Results

Spectrum $`|S(t)|`$ of the **zebra** image for $`p = 1.01`$, colored by the four filtering bands:

<p align="center"><img src="images/spectrum_zebra_p1.01.png" width="700" /></p>

Spectrum $`|S(t)|`$ of the **brain** image for $`p = 1.01`$:

<p align="center"><img src="images/spectrum_pet_p1.01.png" width="700" /></p>

---

## Requirements

- MATLAB. The code was developed around R2019a.
- Image Processing Toolbox, for `imread`, `imresize`, `rgb2gray` and `imshow`.

## Data & directory tree

```
pLaplaceFramework
├── pLaplace/
│   ├── lapi.m                          # discrete p-Laplacian Δ_p u
│   ├── grad.m                          # forward-difference gradient (Chambolle)
│   └── div.m                           # backward-difference divergence, adjoint of grad
├── pTrasform_Zebra15.m                 # zebra, p = 1.5
├── pTrasform_Zebra101.m                # zebra, p = 1.01 (close to TV)
├── pTrasform_Zebra15adaptive.m         # zebra, p = 1.5, adaptive time step, small image
├── pTrasform_PET15.m                   # brain image, p = 1.5
├── pTrasform_PET15Ver2.m               # brain image, p = 1.5, longer evolution
├── pTrasform_PET101.m                  # brain image, p = 1.01
├── pTrasform_PET15Normalized.m         # brain image, normalized flow
├── pTrasform_PET15Ver2Normalized.m     # brain image, normalized flow, longer evolution
├── SpecTV_grayscale/                   # reference TV spectral decomposition (G. Gilboa)
├── pTrasform_Zebra101/                 # compiled Windows build (MATLAB Runtime R2019a)
├── images/                             # figures used in this README
├── zebra_media_gmu.jpg                 # test image
└── T0_brain3.bmp                       # test image
```

Notes on the variants:

- **Discrete operator.** `lapi.m` follows *"Stable Explicit p-Laplacian Flows based on Nonlinear Eigenvalue Analysis"*.
- **Adaptive time step.** `pTrasform_Zebra15adaptive.m` sets the step at each iteration to
  $`\Delta t = -\delta\,\langle u_t, u\rangle / \lVert u_t\rVert^2`$.
- **Normalized flow.** The `*Normalized.m` scripts evolve
  $`u_t = \Delta_p u \,/\, \lVert \nabla u \rVert_p^{\,p-1}`$ and use $`\alpha = 1`$.

## Run algorithm

Run the scripts from the repository root, so that `./pLaplace` and the images are found:

```matlab
% Zebra image, p = 1.5
pTrasform_Zebra15

% Zebra image, p = 1.01 (near the TV case)
pTrasform_Zebra101

% Reference TV spectral decomposition
cd SpecTV_grayscale; demo_specTV_grayscale
```

Each script shows $`u`$ and $`u_t`$ while the flow evolves. It then plots the
reconstruction, the residual $`f - \int \phi\,dt`$, the four filtered bands and
the spectrum $`|S(t)|`$.

Main parameters, set at the top of each script:

| Parameter | Meaning |
|-----------|---------|
| `p` | Exponent $`p`$ of the $`p`$-Laplacian, with $`1 < p < 2`$. |
| `dt` | Time step $`\Delta t`$ of the explicit scheme. It must be small for stability. |
| `numOitr` | Number of flow iterations. |
| `N` | Temporal averaging factor applied to the stored evolution before differentiation. |
| `imresize(f, s)` | Downscaling factor of the input image. |
| `tPoints` | Band limits, as fractions of the maximal time, for spectral filtering. |

## Runtime & memory

The scripts store the full evolution $`u(x,t)`$ in memory before computing the
fractional derivative. With the default settings this is very large. For
example, the $`64 \times 90`$ zebra image over $`1.2 \times 10^6`$ iterations needs
about **55 GB** in double precision.

To try the code on an ordinary machine, reduce `numOitr` or the image size, or
increase `dt` within the stability limit. `pTrasform_Zebra15adaptive.m` is a
lighter variant.

## Citation

If you find our work useful, please cite our paper:

```bibtex
@article{cohen2020introducing,
  title   = {Introducing the p-Laplacian spectra},
  author  = {Cohen, Ido and Gilboa, Guy},
  journal = {Signal Processing},
  volume  = {167},
  pages   = {107281},
  year    = {2020},
  doi     = {10.1016/j.sigpro.2019.107281}
}
```

The TV comparison code in `SpecTV_grayscale/` is based on:

> G. Gilboa, "A total variation spectral framework for scale and texture
> analysis", *SIAM Journal on Imaging Sciences*, 7(4):1937–1961, 2014.

Feel free to open issues here.
