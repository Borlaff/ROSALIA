import os
import bottleneck as bn
import numpy as np
from tqdm import tqdm
from astropy.io import fits
from rosalia.utils import execute_cmd
from noisechisel_torch import noisechisel

def detect_sources(data_list):
    detections = np.zeros([data_list[0].shape[0], data_list[0].shape[1], len(data_list)], dtype="int32")
    pbar = tqdm(range(len(data_list)))
    for i in pbar:
        pbar.set_description("Detecting sources ")
        #try:
        res = noisechisel(data_list[i])   # or device="cpu", numthreads=8
        #except Exception as e:
        #    print(f"Warning: {e}")
        #    print("Fallback to CPUs.")
        # res = noisechisel(data_list[i], device="cpu", numthreads=np.max([os.cpu_count()-2,1]))   # or device="cpu", numthreads=8
        detections[:,:,i] = np.array(res.detections.detach().cpu()) 
    return(detections)


def make_saturation_mask(input_name, ext, saturation_level=50000):
    output_satmasked = input_name.replace(".fits", "_ext" + str(ext) + "_satmasked.fits")
    execute_cmd("astarithmetic -h" + str(ext) + " " + input_name + " "+\
                         "set-i i i " + str(saturation_level) + " gt "+\
                         "2 dilate 2 dilate 2 dilate 2 dilate "+\
                         "nan where --output=" + output_satmasked)
    return(output_satmasked)



def make_gnuastro_segmentation_map(input_name, ext, saturation_level=50000, clean=True):
    # Masking saturated pixels

    input_name_clean_ext = make_wcs_clean_extension(input_name, ext)

    output_satmasked = make_saturation_mask(input_name=input_name_clean_ext,
                                                   ext=1, saturation_level=50000)

    ### Fill the gaps to be able to pass it to Noisechisel.
    # 1 - Make a kernel to convolve
    output_kernel = input_name.replace(".fits", "_kernel.fits")
    execute_cmd("astmkprof --kernel=gaussian,2,5 --oversample=1 --output=" + output_kernel)

    # 2 - Convolve the image by the kernel
    output_satmasked_conv = input_name.replace(".fits", "_satmasked_conv.fits")
    execute_cmd("astconvolve " + output_satmasked + " --kernel=" + output_kernel +\
              " --domain=spatial --output=" + output_satmasked_conv)

    # 3 - Fill the gaps with the Neighbours
    output_satfill = input_name.replace(".fits", "_satfill.fits")
    output_satfill_conv = input_name.replace(".fits", "_satfill_conv.fits")

    execute_cmd("astarithmetic " + output_satmasked + " 2 interpolate-maxofregion --output=" + output_satfill)
    execute_cmd("astarithmetic " + output_satmasked_conv + " 2 interpolate-maxofregion --output=" + output_satfill_conv)

    # 4 - Run noisechisel with the fixed versions of the image and the convolved one.
    output_noisechisel = input_name.replace(".fits", "_nc.fits")

    execute_cmd("astnoisechisel " + output_satfill + "  --convolved=" + output_satfill_conv +\
              " --output=" + output_noisechisel)

    output_segment = input_name.replace(".fits", "_ext" + str(ext) + "_sg.fits")
    execute_cmd("astsegment " + output_noisechisel + " --convolved=" + output_satfill_conv + " "+\
              " --gthresh=-10 --objbordersn=0 "+\
              " --output=" + output_segment + " --rawoutput")

    if clean:
        execute_cmd("rm " + output_satmasked)
        execute_cmd("rm " + output_kernel)
        execute_cmd("rm " + output_satmasked_conv)
        execute_cmd("rm " + output_satfill)
        execute_cmd("rm " + output_satfill_conv)
        execute_cmd("rm " + output_noisechisel)

    return(output_segment)



############################
def make_wcs_clean_extension(input_name, ext):
    input_fits = fits.open(input_name, memmap=True)
    wcsname_location_in_header = np.where(np.array(input_fits[ext].header) == "WCSNAME")[0][0]
    #print(wcsname_location_in_header)
    output_name = input_name.replace(".fits", "_ext" + str(ext) + ".fits")

    cmd = "astcrop " + input_name + " -K --mode=img --section=:,: -h" + str(ext) + " --hendwcs=" + str(wcsname_location_in_header) + " -o " +  output_name
    execute_cmd(cmd)

    return(output_name)



############################
def astmkcatalog(input_name, ext, clean=True, verbose=False):
    # This program comprises the steps to generate a catalog with Gnuastro on an image.
    # Input: input_name - Name of the fits to analyze
    # ext: Extension of the fits to analyze.

    image_wcs_cleaned_extension_name = make_wcs_clean_extension(input_name, ext)

    execute_cmd("astnoisechisel -K -h1 " + image_wcs_cleaned_extension_name)

    detected_name = image_wcs_cleaned_extension_name.replace(".fits", "_detected.fits")
    execute_cmd("astsegment -K " + detected_name)

    segmented_name = image_wcs_cleaned_extension_name.replace(".fits", "_detected_segmented.fits")

    output_name = image_wcs_cleaned_extension_name.replace(".fits", "_detected_segmented_cat.fits")

    cmd = "astmkcatalog -K --ra --dec --x --y --clumpscat " + segmented_name + " --output " + output_name
    if not clean:
        if verbose:
            print(cmd)
    execute_cmd(cmd)

    #output_name = output_name.replace(".csv", "_c.csv")
    output_catalog = fits.open(output_name, memmap=True)

    if verbose:
        print("###############################################")
        print("Catalog for " + input_name + " ["+str(ext)+"]")
        print("saved in " + output_name)
        print("###############################################")

    if clean:
        execute_cmd("rm " + detected_name)
        execute_cmd("rm " + segmented_name)

    return({"output_name": output_name, "output_catalog": output_catalog})



#####################################################


def correct_sky(input_name, ext, flat=False, overwrite=True, clean=True, verbose=False):
    # So, lets write a program that does a flat sky background correction for us.
    # Run noisechisel with the default parameters
    stdout = execute_cmd("astnoisechisel --outliernumngb=5 -K -h" + str(ext) + " " + input_name)
    detected_name = input_name.replace(".fits", "_detected.fits")

    if not os.path.exists(detected_name):
        return({"skylvl": np.nan, "input_name": input_name, "ext": ext})

    # Open the detected fits file
    input_fits = fits.open(input_name)
    detected_fits = fits.open(detected_name)

    if flat:
        sky_sample = input_fits[ext].data[np.where(detected_fits["DETECTIONS"].data == 0)]
        sky_level = bn.nanmedian(sky_sample)

    else:
        sky_level = detected_fits["SKY"].data 

    if verbose:
        print("Flat sky level:" + str(sky_level))
        print("Subtracting from " + input_name + "[" + str(ext) + "]")
        print("Storing in header KEYWORD SKYLVL1")


    if overwrite:
        try:
            input_fits[ext].header["SKYLVL1"] = input_fits[ext].header["SKYLVL1"] + bn.nanmedian(sky_level)
        except:
            input_fits[ext].header["SKYLVL1"] = bn.nanmedian(sky_level)
        input_fits[ext].data = input_fits[ext].data - sky_level
        input_fits.verify("silentfix")
        input_fits.writeto(input_name, overwrite=True)

    input_fits.close()
    detected_fits.close()

    if clean:
        execute_cmd("rm " + detected_name)

    return({"skylvl": sky_level, "input_name": input_name, "ext": ext})