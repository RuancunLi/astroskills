#!/usr/bin/env python3
"""
cutimg skill usage example

Demonstrates how to use the cutimg skill for preprocessing
survey images for photometry or SED fitting.
"""

from galfits.images import image
from galfits.galaxy import coordinates_transfer
from galfits import gsutils
import numpy as np

# Target definition
tagname = "J0351-1219"
ra, dec = 57.91759, -12.32013  # degrees
z = 3.29764
ebv = 0.0376
cutr = 30  # arcsec

# Survey-specific parameters
# UVOT PSF FWHM (arcsec) for different bands
psfFWHM_UVOT = {
    'UVW2': 2.92,
    'UVM2': 2.45,
    'UVW1': 2.37,
    'U': 2.37,
    'B': 2.19,
    'V': 2.18,
}

# SDSS effective wavelengths for flux conversion (nm)
sdss_waves = {
    'u': 355.7,
    'g': 482.5,
    'r': 626.1,
    'i': 762.5,
    'z': 913.4,
}

# Galex band PSF FWHM (arcsec)
psfFWHM_Galex = {
    'FUV': 4.0,
    'NUV': 4.5,
}

def process_uvot_band(band, datapath, cutpath):
    """
    Process a single UVOT band image
    """
    # Load image
    psf_fwhm = psfFWHM_UVOT[band]
    
    img = image(
        datapath + f'{{obsid}}/uvot/image/sw{obsid}}{{keywords[band]}}_sk.img.gz',
        hdu=1,
        unit='cR'
    )
    
    # Get metadata
    header = img.hdu[0].header
    expt = header['EXPOSURE']
    
    # Load data
    data = np.array(img.data.data, dtype=np.float32)
    
    # Create sky mask (convolved image to detect edges)
    kernel = np.ones((5, 5), dtype=np.float32)
    kernel /= np.sum(kernel)
    conv = np.convolve(data, kernel, mode='same')
    mask = (conv == 0.)
    
    # Calculate sky statistics
    sky_mean, sky_median, sky_std = gsutils.sigma_clipped_stats(
        data, sigma=3.0, maxiters=10, mask=mask
    )
    
    # Subtract sky
    data -= sky_median
    
    # Normalize by exposure time
    data /= expt
    
    # Update image
    img.data.data = data
    
    # Extract cutout
    imcut, cp = img.img_cut(ra, dec, cutr)
    
    # Calculate sigma image
    sigmaimg = img.cal_sigma_image(expt, gain=1., fac1=1., fac2=1.)
    sigmaimg[np.isnan(sigmaimg)] = 1e3  # large value for NaNs
    
    # Generate detection mask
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
    
    # Store cut sigma
    img.cut_sigma_image = sigmaimg[cp[2]:cp[3], cp[0]:cp[1]]
    
    # Handle NaN values
    img.cut_mask_image = mask0
    img.cut_mask_image[np.isnan(img.cut_image)] = 1
    
    # Write output
    outname = cutpath + f'uvot_{band}.fits'
    img.write_imcut(ra, dec, outname, header=header)
    
    return outname

def process_sdss_band(band, datapath, cutpath):
    """
    Process a single SDSS band image
    """
    img = image(
        datapath + f'sdss_{band}.fits',
        hdu=0,
        unit='cR'
    )
    
    header = img.hdu[0].header
    expt = float(header['EXPTIME'])
    
    # Load and subtract sky
    data0 = img.data.data
    
    sky_mean, sky_median, sky_std = gsutils.sigma_clipped_stats(
        data0, sigma=3.0, maxiters=5
    )
    
    img.data.data = data0 - sky_median
    
    # Normalize by exposure
    data = img.data.data / expt
    
    # Extract cutout
    imcut, cp = img.img_cut(ra, dec, cutr)
    
    # Calculate sigma image
    sigmaimg = img.cal_sigma_image(expt, gain=1.)
    sigmaimg[np.isnan(hdu[0].data)] = 1e10
    
    # Generate detection mask
    mask0 = img.generate_cutmask(
        1.7,  # SDSS PSF FWHM (arcsec)
        data=np.array(imcut),
        nsigma=2.0,
        npixels=15,
        nlevels=16,
        contrast=0.001,
        deblend=True,
        growmethod=True,
        max_grow_size=15,
        addgrow=3
    )
    
    img.cut_sigma_image = sigmaimg[cp[2]:cp[3], cp[0]:cp[1]]
    img.cut_mask_image = np.array(mask0, dtype=np.float32)
    img.cut_mask_image[np.isnan(img.cut_image)] = 1.0
    
    outname = cutpath + f'sdss_{band}.fits'
    img.write_imcut(ra, dec, outname, header=header)
    
    return outname

def main():
    """
    Main processing workflow
    """
    # Setup paths
    datapath = f"./data/{tagname}/"
    cutpath = f"./datacut/{tagname}/"
    
    if not os.path.exists(cutpath):
        os.makedirs(cutpath)
    
    print(f"Processing {tagname}")
    print(f"  Target: RA={ra:.5f}, Dec={dec:.5f}, z={z:.3f}")
    print(f"  Cutout radius: {cutr} arcsec")
    
    # Process UVOT bands
    uvot_bands = ['UVW2', 'UVM2', 'UVW1', 'U', 'B', 'V']
    for band in uvot_bands:
        try:
            outname = process_uvot_band(band, datapath, cutpath)
            print(f"  ✓ Processed UVOT {band}")
        except Exception as e:
            print(f"  ✗ Failed UVOT {band}: {e}")
    
    # Process SDSS bands
    sdss_bands = ['u', 'g', 'r', 'i', 'z']
    for band in sdss_bands:
        try:
            outname = process_sdss_band(band, datapath, cutpath)
            print(f"  ✓ Processed SDSS {band}")
        except Exception as e:
            print(f"  ✗ Failed SDSS {band}: {e}")
    
    print(f"\nCompleted! All cutouts saved to {cutpath}")
    print(f"Ready for SED fitting or GALFIT analysis")

if __name__ == "__main__":
    main()
