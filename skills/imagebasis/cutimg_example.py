#!/usr/bin/env python3
"""
cutimg example snippets (agent-readable reference)

This file is intentionally snippet-oriented.
It is not intended to be executed as a full script.
Use sections below as copy/paste templates when implementing workflow code.

============================================================
Common setup (shared by all surveys)
============================================================
```python
import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from scipy.signal import convolve2d
import galfits.images as IM
from galfits import gsutils

tagname = "J0351-1219"
datapath = f"./data/{tagname}/"
cutpath = f"./datacut/{tagname}/"
ra, dec = 57.91759, -12.32013
cutr = 30
```

============================================================
Default sky subtraction (all surveys except 2MASS)
============================================================
```python
# Default policy: subtract sigma-clipped median only
sky_mean, sky_median, sky_std = sigma_clipped_stats(data_org, sigma=3.0, maxiters=5)
img.data.data = data_org - sky_median
```

============================================================
UVOT cutout procedure
============================================================
```python
keywords = {
    "UVW2": "uw2", "UVM2": "um2", "UVW1": "uw1",
    "U": "uuu", "B": "ubb", "V": "uvv",
}
psfFWHM = {
    "UVW2": 2.92, "UVM2": 2.45, "UVW1": 2.37,
    "U": 2.37, "B": 2.19, "V": 2.18,
}

for Band in ["UVW2", "UVM2", "UVW1", "U", "B", "V"]:
    imgname = datapath + f"{obsid}/uvot/image/sw{obsid}{keywords[Band]}_sk.img.gz"
    hdu = fits.open(imgname)
    header = hdu[1].header
    expt = header["EXPOSURE"]

    img = IM.image(imgname, hdu=1, unit="cR")
    data = np.array(img.data.data, dtype=np.float32)

    kernel = np.ones((5, 5), dtype=np.float32)
    kernel /= np.sum(kernel)
    conv = convolve2d(data, kernel, mode="same")
    mask = (conv == 0.0)

    _, sky_median, _ = sigma_clipped_stats(data, sigma=3.0, maxiters=10, mask=mask)
    data = (data - sky_median) / expt
    data[mask] = np.nan
    img.data.data = data

    imcut, cp = img.img_cut(ra, dec, cutr)
    sigimg = img.cal_sigma_image(expt, gain=1.0, fac1=1.0, fac2=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]

    mask0 = img.generate_cutmask(psfFWHM[Band], data=np.array(imcut), nsigma=2.0, npixels=10,
                                 nlevels=16, contrast=0.001, deblend=True,
                                 growmethod=True, max_grow_size=8, addgrow=3)
    img.cut_mask_image = mask0
    img.cut_mask_image[np.isnan(img.cut_image)] = 1

    outname = cutpath + f"uvot_{Band}.fits"
    img.write_imcut(ra, dec, outname, header=header)
```

============================================================
SDSS cutout procedure
============================================================
```python
for band in ["u", "g", "r", "i", "z"]:
    fname = datapath + f"sdss_{band}.fits"
    hdu = fits.open(fname)
    header = hdu[0].header
    expt = float(header["EXPTIME"])

    img = IM.image(fname, hdu=0, unit="cR")
    data_org = hdu[0].data

    # Default sky subtraction
    _, sky_median, _ = sigma_clipped_stats(data_org, sigma=3.0, maxiters=5)
    img.data.data = data_org - sky_median

    imcut, cp = img.img_cut(ra, dec, cutr)
    sigimg = img.cal_sigma_image(expt, gain=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]

    mask0 = img.generate_cutmask(1.3, data=np.array(imcut), nsigma=2.0, npixels=10,
                                 nlevels=16, contrast=0.001, deblend=True,
                                 growmethod=True, max_grow_size=8, addgrow=3)
    img.cut_mask_image = mask0
    img.cut_mask_image[np.isnan(img.cut_image)] = 1

    outname = cutpath + f"sdss_{band}.fits"
    img.write_imcut(ra, dec, outname, header=header)
```

============================================================
DESI cutout procedure
============================================================
```python
for band in ["g", "r", "z"]:
    fname = datapath + f"desi_{band}.fits"
    hdu = fits.open(fname)
    header = hdu[0].header
    expt = 200.0  # or project-specific convention

    img = IM.image(fname, hdu=0, unit="cR")
    data_org = hdu[0].data

    # Default sky subtraction
    _, sky_median, _ = sigma_clipped_stats(data_org, sigma=3.0, maxiters=5)
    img.data.data = data_org - sky_median

    imcut, cp = img.img_cut(ra, dec, cutr)
    sigimg = img.cal_sigma_image(expt, gain=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]

    mask0 = img.generate_cutmask(1.3, data=np.array(imcut), nsigma=2.0, npixels=10,
                                 nlevels=16, contrast=0.001, deblend=True,
                                 growmethod=True, max_grow_size=15, addgrow=3)
    img.cut_mask_image = mask0
    img.cut_mask_image[np.isnan(img.cut_image)] = 1

    outname = cutpath + f"desi_{band}.fits"
    img.write_imcut(ra, dec, outname, header=header)
```

============================================================
2MASS sky subtraction (required special case)
============================================================
```python
# Required special handling for 2MASS: polynomial sky model
Bands = ["J", "H", "K"]
for Band in Bands:
    band = Band
    img = IM.image(datapath + "2mass_{0}_tile.fits".format(band), hdu=0, unit="cR")
    hdu = fits.open(datapath + "2mass_{0}_tile.fits".format(band))

    header = hdu[0].header
    data_org = hdu[0].data

    ss_imgname = "./2mass_{0}_ssimg.fits".format(band)

    maskplus = img.sky_subtraction(polyfit=True, order=3, filepath=ss_imgname,
                                   psfFWHM=3, nsigma=5.0, npixels=5,
                                   max_grow_size=10, addgrow=4)

    sky_mean, sky_median, sky_std = sigma_clipped_stats(data_org, sigma=3.0, maxiters=5)
    immin = 2 * sky_std
    immax = 6 * sky_std
    m = np.array(maskplus, dtype=float)
    m_vis = np.ma.masked_where(m == 0, m)

    fig = plt.figure(figsize=(18, 10))
    ax1 = fig.add_subplot(131)
    ax1.imshow(gsutils.normimg(data_org, immin, immax, sky=sky_median, frac=0.6),
               cmap="seismic", origin="lower", vmin=-1, vmax=1, interpolation="nearest")
    ax1.imshow(m_vis, cmap="Blues", origin="lower", alpha=0.5,
               interpolation="nearest", vmin=0, vmax=1)

    ax2 = fig.add_subplot(132)
    ax2.imshow(gsutils.normimg(data_org - img.data.data, immin, immax, sky=sky_median, frac=0.6),
               cmap="seismic", origin="lower", vmin=-1, vmax=1, interpolation="nearest")

    ax3 = fig.add_subplot(133)
    ax3.imshow(gsutils.normimg(img.data.data, immin, immax, frac=0.6),
               cmap="seismic", origin="lower", vmin=-1, vmax=1, interpolation="nearest")

    plt.savefig(datapath + "2mass_{0}ss.png".format(band), dpi=200, bbox_inches="tight")
    plt.close()

    # Continue with normal cutout flow after sky subtraction
    imcut, cp = img.img_cut(ra, dec, cutr)
    sigimg = img.cal_sigma_image(100.0, gain=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]
    img.cut_mask_image = np.zeros_like(img.cut_sigma_image, dtype=bool)
    img.cut_mask_image[np.isnan(img.cut_image)] = True
    outname = cutpath + "2mass_{0}.fits".format(Band)
    img.write_imcut(ra, dec, outname, header=header)

    # Empirical PSF for 2MASS (required for this survey)
    outpsf = cutpath + "2mass_{0}_psf.fits".format(band)
    epsf = img.generate_PSFs(
        psfFWHM=3,
        data=img.data.data,
        nsigma=2.0,
        npixels=15,
        sigmaimg=sigimg,
        crossmatch=True,
        starcord_list=None,
        fluxthreshould=0.1,
        qt=0.85,
        sigfwhm=1.5,
        medianfwhm=3,
        size=41,
        isolate=0.3,
        central_tol=2,
        droppsf=[],
        plot=True,
        figurepath="{0}{1}_".format(datapath, band),
        notfit=False,
        photutils_method=False,
        oversampling=1,
        a_TV=0,
        a_sky=0,
        learning_rate=2e-5,
        num_steps=80000,
        makestackpsf=False,
        filepaths=outpsf,
        verbose=False,
    )
```

============================================================
VISTA cutout procedure
============================================================
```python
for band in ["J", "H", "Ks"]:
    fname = datapath + f"vista_{band}_tile.fits"
    hdu = fits.open(fname)
    header = hdu[0].header
    expt = header["EXPTIME"]

    img = IM.image(fname, hdu=0, unit="cR")

    # Default sky subtraction
    _, sky_median, _ = sigma_clipped_stats(hdu[0].data, sigma=3.0, maxiters=5)
    img.data.data = hdu[0].data - sky_median

    imcut, cp = img.img_cut(ra, dec, cutr)
    sigimg = img.cal_sigma_image(expt, gain=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]

    mask0 = img.generate_cutmask(3.0, data=np.array(imcut), nsigma=2.0, npixels=10,
                                 nlevels=16, contrast=0.001, deblend=False,
                                 growmethod=True, max_grow_size=10, addgrow=3)
    img.cut_mask_image = mask0
    img.cut_mask_image[np.isnan(img.cut_image)] = 1

    outname = cutpath + f"vista_{band}.fits"
    img.write_imcut(ra, dec, outname, header=header)
```

============================================================
WISE cutout procedure
============================================================
```python
psfFWHMs = {"W1": 6.1, "W2": 6.4, "W3": 6.5, "W4": 12.0}

for band in ["W1", "W2", "W3", "W4"]:
    fname = datapath + f"allwise_{band}_cut.fits"
    hdu = fits.open(fname)
    header = hdu[0].header

    img = IM.image(fname, unit="cR")
    data_org = hdu[0].data

    # Default sky subtraction
    _, sky_median, _ = sigma_clipped_stats(data_org, sigma=3.0, maxiters=5)
    img.data.data = data_org - sky_median

    imcut, cp = img.img_cut(ra, dec, 50)
    sigimg = img.cal_sigma_image(200.0, gain=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]

    mask0 = img.generate_cutmask(psfFWHMs[band], data=np.array(imcut), nsigma=2.0, npixels=10,
                                 nlevels=16, contrast=0.001, deblend=False,
                                 growmethod=True, max_grow_size=10, addgrow=3)
    img.cut_mask_image = mask0

    outname = cutpath + f"wise_{band}_cut.fits"
    img.write_imcut(ra, dec, outname, header=header)
```

============================================================
unWISE cutout procedure
============================================================
```python
psfFWHMs = {"W1": 6.1, "W2": 6.4}

for band in ["W1", "W2"]:
    fname = datapath + f"unwise_{band}_cut.fits"
    hdu = fits.open(fname)
    header = hdu[0].header

    img = IM.image(fname, unit="cR")
    data_org = hdu[0].data

    # Default sky subtraction
    _, sky_median, _ = sigma_clipped_stats(data_org, sigma=3.0, maxiters=5)
    img.data.data = data_org - sky_median

    imcut, cp = img.img_cut(ra, dec, 40)
    sigimg = img.cal_sigma_image(200.0, gain=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]

    mask0 = img.generate_cutmask(psfFWHMs[band], data=np.array(imcut), nsigma=2.0, npixels=10,
                                 nlevels=16, contrast=0.001, deblend=False,
                                 growmethod=True, max_grow_size=10, addgrow=1)
    img.cut_mask_image = mask0

    outname = cutpath + f"unwise_{band}_cut.fits"
    img.write_imcut(ra, dec, outname, header=header)
```

============================================================
Pan-STARRS cutout and empirical PSF generation
============================================================
```python
for band in ["g", "r", "i", "z", "y"]:
    fname = datapath + f"ps1_{band}.fits"
    hdu = fits.open(fname)
    header = hdu[0].header
    expt = header["EXPTIME"]

    img = IM.image(fname, hdu=0, unit="cR")
    data_org = hdu[0].data

    # Default sky subtraction
    _, sky_median, _ = sigma_clipped_stats(data_org, sigma=3.0, maxiters=5)
    img.data.data = data_org - sky_median

    imcut, cp = img.img_cut(ra, dec, cutr)
    sigimg = img.cal_sigma_image(expt, gain=1.0)
    img.cut_sigma_image = sigimg[cp[2]:cp[3], cp[0]:cp[1]]

    mask0 = img.generate_cutmask(1.7, data=np.array(imcut), nsigma=2.0, npixels=10,
                                 nlevels=16, contrast=0.001, deblend=False,
                                 growmethod=True, max_grow_size=10, addgrow=3)
    mask0[np.isnan(imcut)] = 1.0
    img.cut_mask_image = np.array(mask0, dtype=np.float32)

    outname = cutpath + f"ps1_{band}_cut.fits"
    img.write_imcut(ra, dec, outname, header=header)

    # Empirical PSF for Pan-STARRS
    outpsf = cutpath + f"ps1_{band}_psf.fits"
    epsf = img.generate_PSFs(
        psfFWHM=1.7,
        data=img.data.data,
        nsigma=2.0,
        npixels=30,
        sigmaimg=sigimg,
        crossmatch=True,
        starcord_list=None,
        fluxthreshould=0.1,
        qt=0.1,
        sigfwhm=1,
        medianfwhm=6,
        size=61,
        isolate=0.3,
        central_tol=2,
        droppsf=[],
        plot=True,
        figurepath=datapath + "{0}_".format(band),
        notfit=False,
        photutils_method=False,
        oversampling=1,
        a_TV=0,
        a_sky=0,
        learning_rate=2e-5,
        num_steps=80000,
        makestackpsf=False,
        filepaths=outpsf,
        verbose=False,
    )
```
"""
