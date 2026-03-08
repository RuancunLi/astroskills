# cutimg - Image Cutout and Preprocessing Skill

## Description

This skill provides capabilities for cutting out and preprocessing astronomical images from various surveys (UVOT, SDSS, DESI, 2MASS, VISTA, WISE/UNWISE, Pan-STARRS) around a target coordinate. It handles sky subtraction, background normalization, exposure time correction, sigma image calculation, and mask generation.

## Key Features

- **Multi-survey support**: Handles FITS images from Swift UVOT, SDSS, DESI, 2MASS, VISTA, WISE, UNWISE, and Pan-STARRS
- **Sky subtraction**: Uses sigma-clipped statistics for robust background estimation
- **Exposure normalization**: Normalizes flux by exposure time for proper surface brightness units
- **Cutout generation**: Creates square cutouts around specified RA/Dec coordinates
- **Uncertainty mapping**: Calculates sigma images (error maps) from read noise and Poisson statistics
- **Source masking**: Generates detection masks using SExtractor-like parameters (deblending, growth)
- **PSF modeling**: Supports PSF generation for VISTA and 2MASS images

## Capabilities

```python
# Core operations
- Sky subtraction: sigma_clipped_stats()
- Exposure normalization: divide by EXPTIME
- Image cutout: img_cut(ra, dec, radius_arcsec)
- Sigma image: cal_sigma_image(expt, gain)
- Mask generation: generate_cutmask(psf_fwhm, nsigma, npixels, deblend)
- Write output: write_imcut(ra, dec, filename, header)

# Supported surveys
# UVOT: UVW2, UVM2, UVW1, U, B, V
# SDSS: u, g, r, i, z
# DESI: g, r, z
# 2MASS: J, H, Ks
# VISTA: J, H, Ks
# WISE/UNWISE: W1, W2, W3, W4
# Pan-STARRS: g, r, i, z, y
```

## Dependencies

```python
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM, z_at_value
from astropy.io import fits
from astropy.time import Time
import os
import shutil
import galfits.images as IM  # Custom library for galaxy fitting
import galfits.galaxy as gala
from galfits import gsutils
import gzip
import json
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
from scipy.signal import convolve2d
from scipy.ndimage import binary_dilation
from reproject import reproject_exact, reproject_adaptive
import jax.numpy as jnp
```

## Usage Example

```python
from galfits.images import image

# Define target
tagname = "J0351-1219"
ra, dec = 57.91759, -12.32013  # Target coordinates (degrees)
z = 3.29764  # Redshift
ebv = 0.0376  # Galactic extinction
cutr = 30  # Cutout radius (arcsec)

# Setup paths
datapath = f"./data/{tagname}/"
cutpath = f"./datacut/{tagname}/"

# For UVOT images
keywords = {
    'UVW2': 'uw2',
    'UVM2': 'um2',
    'UVW1': 'uw1',
    'U': 'uuu',
    'B': 'ubb',
    'V': 'uvv',
}
psfFWHM = {
    'UVW2': 2.92,
    'UVM2': 2.45,
    'UVW1': 2.37,
    'U': 2.37,
    'B': 2.19,
    'V': 2.18,
}

Bands = ['UVW2', 'UVM2', 'UVW1', 'U', 'B', 'V']

for Band in Bands:
    # Load image
    img = IM.image(
        datapath + f'{{obsid}}/uvot/image/sw{{obsid}}{{keywords[Band]}}_sk.img.gz',
        hdu=1,
        unit='cR'
    )
    
    # Get header and exposure
    hdu = fits.open(imgpath)
    header = hdu[1].header
    expt = hdu[1].header['EXPOSURE']
    
    # Load data
    data = np.array(img.data.data, dtype=np.float32)
    
    # Sky subtraction: create mask and subtract
    kernel = np.ones((5, 5), dtype=np.float32)
    kernel /= np.sum(kernel)
    conv = convolve2d(data, kernel, mode='same')
    mask = (conv == 0.)
    
    sky_mean, sky_median, sky_std = sigma_clipped_stats(
        data, sigma=3.0, maxiters=10, mask=mask
    )
    
    # Subtract sky
    data -= sky_median
    
    # Normalize by exposure
    data /= expt
    
    # Update image
    img.data.data = data
    img.cut_mask_image = np.zeros_like(data)
    
    # Extract cutout
    imcut, cp = img.img_cut(ra, dec, cutr)
    
    # Calculate sigma image
    sigmaimg = img.cal_sigma_image(expt, gain=1., fac1=1., fac2=1.)
    sigmaimg[np.isnan(sigmaimg)] = 1e3
    
    # Store cut sigma
    img.cut_sigma_image = sigmaimg[cp[2]:cp[3], cp[0]:cp[1]]
    
    # Generate detection mask
    psf_fwhm = psfFWHM[Band]
    mask0 = img.generate_cutmask(
        psf_fwhm,
        data=np.array(imcut),
        nsigma=2.0,
        npixels=10,
        nlevels=16,
        contrast=0.001,
        deblend=True,
        growmethod=True,
        max_grow_size=8,
        addgrow=3
    )
    
    img.cut_mask_image = mask0
    img.cut_mask_image[np.isnan(img.cut_image)] = 1
    
    # Write output
    outname = cutpath + f'uvot_{{Band}}.fits'
    img.write_imcut(ra, dec, outname, header=header)

print(f"Processed {len(Bands)} UVOT bands for {tagname}")
```

## Workflow Summary

1. **Load image** using `galfits.images.image()`
2. **Extract metadata** from FITS header (EXPTIME, coordinates)
3. **Create sky mask** by convolving with kernel and identifying zero-value regions
4. **Calculate sky statistics** using sigma-clipping on unmasked pixels
5. **Subtract sky** and normalize by exposure time
6. **Generate cutout** using `img_cut(ra, dec, cutr)`
7. **Calculate sigma image** using `cal_sigma_image(expt, gain)`
8. **Generate detection mask** using `generate_cutmask()` with survey-specific PSF FWHM
9. **Write FITS output** with proper WCS and header preservation

## Tips

- Use appropriate PSF FWHM values for each survey/instrument combination
- Adjust `nsigma` and `npixels` parameters based on image depth and target brightness
- For crowded fields, increase `deblend=True` and `max_grow_size`
- Set `gain` parameter based on detector characteristics (default to 1.0 if unknown)
- For UVOT images, handle gz-compressed files using gzip
- Always mask NaN values after processing to avoid numerical issues

## Notes

- This skill requires the `galfits` package, which provides specialized image handling for astronomical data
- The `galfits` library uses `unit='cR'` by default, which preserves count rates
- PSF FWHM values should be calibrated for each survey and filter
- The mask generation uses SExtractor-like algorithms adapted for point source detection
- For co-added images, ensure proper exposure time weighting
