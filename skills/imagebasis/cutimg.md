# cutimg - Standard Multi-Survey Cutout Procedure

## Purpose
This document defines a standard, reusable image-cutout workflow for multiple surveys.
It is designed for agents: read this file for the rules and `cutimg_example.py` for copyable snippet blocks.

Reference snippets: `skills/imagebasis/cutimg_example.py`

## Scope
Supported surveys and instruments:
- Swift UVOT: `UVW2`, `UVM2`, `UVW1`, `U`, `B`, `V`
- SDSS: `u`, `g`, `r`, `i`, `z`
- DESI Legacy: `g`, `r`, `z`
- 2MASS: `J`, `H`, `K`
- VISTA: `J`, `H`, `Ks`
- WISE: `W1`, `W2`, `W3`, `W4`
- unWISE: `W1`, `W2`
- Pan-STARRS: `g`, `r`, `i`, `z`, `y`

## Core Rule Set
- Use `IM.image(...)` to load images and keep `unit='cR'` unless explicitly overridden.
- Extract a cutout centered on target coordinates with `img.img_cut(ra, dec, cutr)`.
- Build sigma map with `img.cal_sigma_image(expt, gain=1.)` and propagate the cutout slice.
- Build mask with `img.generate_cutmask(...)` using survey-appropriate `psfFWHM`.
- Always mask NaN pixels in `img.cut_mask_image`.
- Write output with `img.write_imcut(ra, dec, outname, header=header)`.

## Sky Subtraction Policy
- Default for all surveys except 2MASS:
  - Compute `sky_median` with `sigma_clipped_stats`.
  - Subtract as `img.data.data = img.data.data - sky_median`.
- Special handling for 2MASS only:
  - Use polynomial sky model with `img.sky_subtraction(polyfit=True, order=3, ...)`.
  - This is required due to broad background structure in 2MASS tiles.
  - See snippet section `2MASS sky subtraction (required special case)` in `cutimg_example.py`.

## Standard Workflow
1. Initialize target info (`tagname`, `ra`, `dec`, `cutr`, paths).
2. For each survey and band:
   - Load image and header.
   - Apply sky subtraction policy (default or 2MASS special).
   - Optionally divide by exposure where required by the instrument product.
   - Cut image around target.
   - Build sigma map and mask.
   - Save cut FITS.
3. For surveys where PSF products are needed, generate or prepare PSF files.
4. Optionally save QC plots (cutout + mask overlays, sky subtraction diagnostics).

## Instrument Procedures

### 1) UVOT
Goal: cut UVOT `_sk.img.gz` images and produce clean science, sigma, and mask layers.

Procedure:
- File pattern: `sw{obsid}{keyword}_sk.img.gz`.
- Use `hdu=1` and read `EXPOSURE` from extension header.
- Build edge/background mask from smoothed image (`convolve2d` kernel), estimate sky with sigma clipping, subtract median sky.
- Divide by exposure time.
- Create cutout and sigma map (`fac1`, `fac2` may be kept at defaults unless calibrated values are known).
- Generate mask with UVOT-specific PSF FWHM.

Reference snippet:
- `UVOT cutout procedure` in `cutimg_example.py`.

### 2) SDSS
Goal: standard cutout from `sdss_{band}.fits` with median-sky subtraction.

Procedure:
- Load `hdu=0`, read `EXPTIME`.
- Subtract `sky_median` only.
- Cut image, compute sigma image, build mask with SDSS-like PSF (`~1.3-1.7` arcsec depending on seeing policy).
- Save `sdss_{band}.fits` cut product.

Reference snippet:
- `SDSS cutout procedure` in `cutimg_example.py`.

### 3) DESI
Goal: produce cutouts from DESI g/r/z products.

Procedure:
- Load `desi_{band}.fits`.
- Subtract `sky_median` only.
- Use fixed or header-driven exposure convention (keep consistent inside one project).
- Cut image, sigma, mask.
- Save to `desi_{band}.fits`.

Reference snippet:
- `DESI cutout procedure` in `cutimg_example.py`.

### 4) 2MASS
Goal: robustly remove large-scale background before cutout.

Procedure:
- Load `2mass_{band}_tile.fits`.
- Run polynomial sky subtraction:
  - `img.sky_subtraction(polyfit=True, order=3, ...)`
  - Keep mask growth and source-detection parameters consistent across J/H/K.
- Optionally create diagnostic figure with:
  - Original image + source mask
  - Estimated sky component
  - Sky-subtracted image
- Cut image and build sigma/mask after sky subtraction.
- Build empirical PSF with `epsf = img.generate_PSFs(...)` using 2MASS-specific thresholds.
- Save cutout as `2mass_{band}.fits`.
- Save PSF as `2mass_{band}_psf.fits`.

Reference snippet:
- `2MASS sky subtraction (required special case)` in `cutimg_example.py`.

### 5) VISTA
Goal: cut `vista_{band}_tile.fits`.

Procedure:
- Subtract `sky_median` from cutout or full image (choose one project-wide convention).
- Build sigma and mask.
- Save cut FITS.

Reference snippet:
- `VISTA cutout procedure` in `cutimg_example.py`.

### 6) WISE
Goal: cut WISE coadds and generate robust masks for broad PSF channels.

Procedure:
- Load `allwise_{band}_cut.fits`.
- Subtract `sky_median` only.
- Use larger PSF FWHM per band (for example W1/W2 ~6 arcsec, W4 larger).
- Cut image, sigma map, and mask.
- Save `wise_{band}_cut.fits`.

Reference snippet:
- `WISE cutout procedure` in `cutimg_example.py`.

### 7) unWISE
Goal: same logic as WISE but on unWISE cut products.

Procedure:
- Load `unwise_{band}_cut.fits`.
- Subtract `sky_median` only.
- Generate sigma and mask (often smaller grow radius than WISE can be used).
- Save `unwise_{band}_cut.fits`.

Reference snippet:
- `unWISE cutout procedure` in `cutimg_example.py`.

### 8) Pan-STARRS
Goal: produce consistent `ps1_{band}` cutouts and empirical PSFs.

Procedure:
- Load `ps1_{band}.fits`.
- Subtract `sky_median` only.
- Build cutout, sigma, and mask.
- Save `ps1_{band}_cut.fits`.
- Build empirical PSF with `epsf = img.generate_PSFs(...)` using Pan-STARRS-specific thresholds.
- Save PSF as `ps1_{band}_psf.fits`.

Reference snippet:
- `Pan-STARRS cutout and empirical PSF generation` in `cutimg_example.py`.

## Recommended Output Naming
- Science cutout: `{survey}_{band}.fits` or `{survey}_{band}_cut.fits`
- Optional sky-subtracted intermediate: `{survey}_{band}_ssimg.fits`
- Optional PSF: `{survey}_{band}_psf.fits`
- Optional QC plot: `{survey}_{band}_cutmask.png` or `{survey}_{band}ss.png`

## Empirical PSF Policy
- Only build empirical PSFs for 2MASS and Pan-STARRS.
- Use `epsf = img.generate_PSFs(...)` in both cases, but with different parameter sets.
- 2MASS PSF guideline:
  - `psfFWHM=3`, `npixels=15`, `qt=0.85`, `sigfwhm=1.5`, `medianfwhm=3`, `size=41`.
- Pan-STARRS PSF guideline:
  - `psfFWHM=1.7`, `npixels=30`, `qt=0.1`, `sigfwhm=1`, `medianfwhm=6`, `size=61`.
- Keep `sigmaimg` and `filepaths` survey-specific and always write the PSF file per band.

## Quality Checks
- Confirm target coordinates are centered in all cutouts.
- Confirm mask covers contaminating sources but preserves target core.
- Confirm sigma map has no zeros/NaNs in valid pixels.
- Confirm sky subtraction did not remove extended target signal.

## Notes for Agent Authors
- Keep per-survey constants (`psfFWHM`, exposure conventions, mask growth) explicit.
- Prefer one place for paths and target metadata.
- Do not mix 2MASS sky-subtraction strategy with other surveys.
- Treat `cutimg_example.py` as canonical snippet source and this file as policy/specification.
