# pLaplaceFramework

MATLAB implementation of the **p-Laplacian spectral transform** introduced in:

> Ido Cohen and Guy Gilboa, **"Introducing the p-Laplacian spectra"**,
> *Signal Processing*, vol. 167, 107281, 2020.
> [doi:10.1016/j.sigpro.2019.107281](https://doi.org/10.1016/j.sigpro.2019.107281)

The code decomposes an image into spectral components driven by the
p-Laplacian gradient flow (1 < p < 2). It extends the total-variation (TV)
spectral framework to a whole family of homogeneous operators. The
decomposition supports spectral filtering (keeping or removing ranges of
"scales") and reconstructs the input image perfectly.

---

## Method overview

For an image `f`, each script:

1. **Evolves the p-Laplacian flow**

   ```
   u_t = Δ_p u = div( |∇u|^(p-2) ∇u ),    u(0) = f
   ```

   The scheme is explicit forward Euler, with `f` normalized to zero mean and
   unit maximum. For 1 < p < 2 the flow reaches its steady state in finite time.

2. **Computes the spectral components** with a fractional time derivative of
   order `α + 1`, where `α = 1/(2 − p)`:

   ```
   φ(t) = t^α / Γ(α + 1) · ∂_t^(α+1) u(t)
   ```

   The fractional derivative is computed in the Fourier domain. The scripts use
   the Grünwald–Letnikov / Euler symbol `((1 − e^{2πik/N}) / dt)^(α+1)`, applied
   to a mirrored (even) extension of `u(t)` to reduce boundary effects.

3. **Reconstructs** the image as `f ≈ ∫ φ(t) dt`. The script displays the
   reconstruction and its residual.

4. **Computes the spectrum** `S(t) = |⟨φ(t), f⟩|` and **filters** the image by
   integrating `φ(t)` over sub-ranges of time. These ranges are 0–1.5%,
   1.5–7.5%, 7.5–20% and 20–100% of the maximal time. The script plots each band
   and the spectrum.

For p = 1 the transform reduces to the TV spectral framework of Gilboa (2014).
The `p = 1.01` scripts approximate that case, and `SpecTV_grayscale/` gives the
exact TV version for comparison.

---

## Repository structure

| Path | Description |
|------|-------------|
| `pLaplace/lapi.m` | Discrete p-Laplacian `Δ_p u`, following *"Stable Explicit p-Laplacian Flows based on Nonlinear Eigenvalue Analysis"*. |
| `pLaplace/grad.m`, `pLaplace/div.m` | Forward-difference gradient and its adjoint (backward-difference divergence), after Chambolle. |
| `pTrasform_Zebra15.m` | Spectral transform of the zebra image, **p = 1.5**. |
| `pTrasform_Zebra101.m` | Zebra image, **p = 1.01** (close to the TV case). |
| `pTrasform_Zebra15adaptive.m` | Zebra image, p = 1.5, with an **adaptive time step** `dt = −δ⟨u_t,u⟩/‖u_t‖²` on a downscaled image. |
| `pTrasform_PET15.m` | Brain PET image (`T0_brain3.bmp`), **p = 1.5**. |
| `pTrasform_PET15Ver2.m` | PET image, p = 1.5, with a longer evolution (1.2M iterations). |
| `pTrasform_PET101.m` | PET image, **p = 1.01**. |
| `pTrasform_PET15Normalized.m`, `pTrasform_PET15Ver2Normalized.m` | PET image with a **normalized flow** `u_t = Δ_p u / ‖∇u‖_p^(p-1)`. This flow uses `α = 1`. |
| `SpecTV_grayscale/` | Reference TV spectral decomposition (G. Gilboa, 2015), used for comparison. Run `demo_specTV_grayscale.m`. |
| `zebra_media_gmu.jpg`, `T0_brain3.bmp` | Test images. |
| `specZebra1_01Color.*`, `specPET1_01Color.eps` | Saved spectrum figures. |
| `pTrasform_Zebra101/`, `pTrasform_Zebra101.prj` | MATLAB Compiler project and a compiled standalone Windows build of `pTrasform_Zebra101`. It requires MATLAB Runtime 9.6 (R2019a). |

---

## Requirements

- MATLAB. The code was developed around R2019a.
- Image Processing Toolbox, for `imread`, `imresize`, `rgb2gray` and `imshow`.

## Usage

Run any of the scripts from the repository root, so that the relative paths to
`./pLaplace` and the images resolve. For example:

```matlab
cd pLaplaceFramework
pTrasform_Zebra15
```

Each script opens a progress bar and periodically shows `u` and `u_t` while
the flow evolves. It then produces figures for the reconstruction, the
residual, the filtered bands and the spectrum `|S(t)|`.

The main parameters are set at the top of each script:

| Parameter | Meaning |
|-----------|---------|
| `p` | Exponent of the p-Laplacian, with 1 < p < 2. |
| `dt` | Time step of the explicit scheme. It must be small for stability. |
| `numOitr` | Number of flow iterations. |
| `N` | Temporal averaging factor applied to the stored evolution before differentiation. |
| `imresize(f, s)` | Downscaling factor of the input image. |
| `tPoints` | Band limits, as fractions of the maximal time, for spectral filtering. |

### ⚠️ Memory and runtime

The scripts store the full evolution `u(x, t)` in memory before computing the
fractional derivative. With the default settings this is very large. For
example, a 64×90 image over 1.2M iterations needs about 55 GB in double
precision. To try the code on an ordinary machine, reduce `numOitr` or the
image size (`imresize` factor), or increase `dt` within the stability limit.
`pTrasform_Zebra15adaptive.m` is a lighter variant.

---

## Citation

If you use this code, please cite:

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
