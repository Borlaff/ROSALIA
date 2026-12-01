import os
import glob
import asdf
import s3fs
from tqdm import tqdm
import rosalia as rs
import numpy as np
from astropy.io import fits
import roman_datamodels.datamodels._datamodels
from astropy.table import Table
import os
import astropy.units as u
from astroquery.mast import MastMissions
from concurrent.futures import ThreadPoolExecutor
import functools
from tqdm import tqdm
from contextlib import redirect_stdout, redirect_stderr

############################
def _parallel_stream_list_or_table_for_inspector(i, input_name, lite):
    """
    Worker function to process an individual index based on explicitly passed parameters.
    
    Parameters:
    - i (int): Current index being processed.
    - input_name (list or Table): The data structure containing exposure identifiers or metadata.
    - lite (bool): Flag passed to the exposure inspector functions.
    
    Returns:
    - exposure_identity: The inspected exposure identity result.
    """
    exposure_identity = None

   

    # MastMissions is a very noisy function, so we will suppress the output.
    with open(os.devnull, 'w') as fnull:
        # Suppress stdout only (use redirect_stderr(fnull) as well to hide errors)
        with redirect_stdout(fnull):
            roman_mast_mission = MastMissions(mission='roman')
            token = os.getenv("MAST_API_TOKEN") 
            roman_mast_mission.login(token=token)# noisy_function()


    # Handle list input
    if isinstance(input_name, (list,)):
        exposure_identity = rs.inspector.exposure_inspector(input_name[i], lite=lite)
        
    # Handle Table input
    elif isinstance(input_name, (Table,)):
        # Retain check for WFI instrument
        if input_name["instrument_name"][0].lower() == "wfi":
            asdf_stream = roman_mast_mission.get_product(uri=input_name["uri"][i])
            exposure_identity = rs.inspector.exposure_inspector_asdf(asdf_stream, lite=lite)
            
    return exposure_identity


############################
def exposure_inspector(input_name, verbose=False, lite=False, parallel=True):
    """
    exposure_inspector: 
    Inspects and returns critical information about the contents of an exposure telescope.
    :param input_name: Exposure file to be inspected. It can be a string with the name of the file, a list of files, or a pattern with *.
    :type input_name: str, list
    :return: Exposure identity - A dictionary with critical information about the exposure, including pointing (right ascension and declination), position angle, telescope, instrument, detector, filter, and a WCS (Astropy and GWCS).
    :rtype: dict, pd.DataFrame
    """

    # If the input is a pattern with *, then we will use glob to find the files 
    # that match the pattern, then we will run convert_ASDF_to_FITS, 
    # and finally run exposure_inspector of the final product. 

    #list_of_files = glob.glob(input_name)
    #if "*" in input_name and input_name.endswith(".asdf"):
    #    output_name = input_name.replace("*", "_").replace(".asdf", ".fits")
    #    input_name = rs.utils.convert_ASDF_to_FITS(asdf_list=list_of_files, output=output_name)
    #    exposure_identity = exposure_inspector_single(input_name, verbose=verbose, lite=lite)
    #    return(exposure_identity)



    # If it is just a string without * wildcard, then we will run exposure_inspector_single directly.
    if isinstance(input_name, (str,)):
        # If we provide a list of files, then we will run exposure_inspector_single for each file,
        # and return a dataframe with the results.
        if "*" in input_name:
            if "s3://" in input_name: # Then is a S3 bucket path. 
                fs = s3fs.S3FileSystem(anon=True)
                s3_files = fs.glob(input_name)
                s3_dir = os.path.dirname(input_name)
                s3_paths = []

                for s3_file in s3_files:
                    s3_paths.append(s3_dir + "/" + os.path.basename(s3_file))
                input_name = s3_paths
                # print(input_name)
            else:
                input_name = glob.glob(input_name)

        else:
            exposure_identity = exposure_inspector_single(input_name, verbose=verbose, lite=lite)
            exposure_identity = combine_dicts([exposure_identity])
            return(exposure_identity)


    # If the input is a MAST stream, bypass the following. 
    if isinstance(input_name, roman_datamodels.datamodels._datamodels.ImageModel):
        exposure_identity = exposure_inspector_single(input_name, verbose=verbose, lite=lite)
        # If the input is a stream, it needs a local basename. 
        exposure_identity["FILENAME"] = input_name["meta"]["filename"]
        exposure_identity = combine_dicts([exposure_identity])
        return(exposure_identity)

    # isinstance("Hello", (float, int, str, list, dict, tuple))     
    if isinstance(input_name, (list, Table)):

        roman_mast_mission = MastMissions(mission='roman')
        token = os.getenv("MAST_API_TOKEN")    
        roman_mast_mission.login(token=token)


        exposure_identities = []
        pbar = tqdm(range(len(input_name)))
        # Pre-process Table column modification once before running threads to ensure thread safety
        if isinstance(input_name, (Table,)):
            if 'instrument_name_1' in input_name.colnames:
                input_name["instrument_name"] = input_name["instrument_name_1"]

        if not parallel: 
            for i in pbar:
                pbar.set_description("Retrieving exposure ")
                if isinstance(input_name, (list,)): 
                    exposure_identity = rs.inspector.exposure_inspector(input_name[i], lite=lite)
                    
                elif isinstance(input_name, (Table,)): 
                    #data_stream = rs.mast.query.stream_roman_mast(products=input_name, row=i)
                    #exposure_identity = rs.inspector.exposure_inspector(data_stream, lite=lite)
                    if input_name["instrument_name"][0].lower() == "wfi":
                        asdf_stream = roman_mast_mission.get_product(uri=input_name["uri"][i])
                        exposure_identity = rs.inspector.exposure_inspector_asdf(asdf_stream, lite=lite)
                exposure_identities.append(exposure_identity)

        if parallel:
            # Define the number of concurrent workers (adjust as needed for network/system capacity)
            max_workers = np.max([os.cpu_count()-2, 1]) # Default to 4 if os.cpu_count() returns None
            # Bind the static arguments (input_name and lite) to create a single-argument callable for executor.map
            worker_func = functools.partial(_parallel_stream_list_or_table_for_inspector, input_name=input_name, lite=lite)
            # Execute tasks concurrently while preserving index order
            with ThreadPoolExecutor(max_workers=max_workers) as executor:
                # executor.map passes each index from range(len(input_name)) as the first argument to worker_func
                exposure_identities = list(tqdm(executor.map(worker_func, range(len(input_name))), total=len(input_name), desc="Retrieving exposure "))

        exposure_identities = combine_dicts(exposure_identities)
        return(exposure_identities)


def exposure_inspector_single(input_name, verbose=False, lite=False):
    """
    Inspects and returns critical information about the contents of a telescope
    exposure, stored as a FITS or ADSF file.

    :param input_name: Exposure file to be inspected
    :type cmd: str
    :return: Exposure identity - A dictionary with critical information about the exposure, including pointing (right ascension and declination), position angle, telescope, instrument, detector, filter, and a WCS (Astropy and GWCS).
    :rtype: dict
    """

    # If the input is a MAST stream, bypass the following. 

    if isinstance(input_name, roman_datamodels.datamodels._datamodels.ImageModel):
        exposure_identity = exposure_inspector_asdf(input_name, verbose=verbose, lite=lite)
        return(exposure_identity)
    
    # Extract input file extension
    filename, file_extension = os.path.splitext(input_name)

    # If the input image is a FITS file, then use astropy.io.fits.open
    if file_extension == ".fits":
        exposure_identity = exposure_inspector_fits(input_name, verbose=verbose, lite=lite)

    # If the input image is a ASDF file, then use asdf.open
    if file_extension == ".asdf":
        exposure_identity = exposure_inspector_asdf(input_name, verbose=verbose, lite=lite)

    return(exposure_identity)



def exposure_inspector_asdf(input_name, telescope="roman", verbose=False, lite=False):

    if isinstance(input_name, (asdf._asdf.AsdfFile,)):
        input_asdf = input_name[telescope]

    elif isinstance(input_name, roman_datamodels.datamodels._datamodels.ImageModel):
        input_asdf = input_name

    elif isinstance(input_name, str):
        if "s3://" in input_name: 
            if verbose: print("Nexus S3 bucket file detected")
            fs = s3fs.S3FileSystem(anon=True)
            input_asdf = asdf.open(fs.open(input_name, 'rb'))[telescope]

        else:
            if verbose: print("Local ASDF file detected")
            input_asdf = asdf.open(input_name)[telescope]

    # Setting up keywords to store the info from the file
    exposure_identity = {}
    exposure_identity["FILENAME"] = input_asdf["meta"]["filename"] # input_name

    #keywords = ["TELESCOP", "INSTRUME", "DETECTOR", "RA_TARG", "DEC_TARG", "SUNANGLE", "BUNIT",
    #            "EXPSTART", "EXPEND", "EXPTIME", "MOONANGL", "DRIZCORR",
    #            "PHOTCORR", "PHOTFLAM", "PHOTPLAM"]

    exposure_identity["INSTRUME"] = input_asdf["meta"]["instrument"]["name"]

    exposure_identity["TELESCOP"] = input_asdf["meta"]["telescope"]
    if exposure_identity["TELESCOP"] == "ROMAN":
        # telescope_class = rs.telescopes.Roman
        detector_svo = "WFI"

    
    #print('Location is stored in data_stream["meta"]["ephemeris"]! ')

    exposure_identity["DETECTOR"]   = input_asdf["meta"]["instrument"]["detector"]
    exposure_identity["FILTER"]     = input_asdf["meta"]["instrument"]["optical_element"]

    exposure_identity["RA_TARG"]    = input_asdf["meta"]["pointing"]["target_ra"]
    exposure_identity["DEC_TARG"]   = input_asdf["meta"]["pointing"]["target_dec"]
    exposure_identity["quaternion"] = [input_asdf["meta"]["pointing"]["quaternion"]]
    exposure_identity["photometry"] = input_asdf["meta"]["photometry"]# ["conversion_megajanskys"]
    # exposure_identity["photometry"] = input_asdf["meta"]["photometry"]["conversion_megajanskys_uncertainty"]
    # exposure_identity["pixel_area"] = input_asdf["meta"]["photometry"]["pixel_area"]
    # data_stream["meta"]["photometry"]["conversion_megajanskys_uncertainty"]
    #exposure_identity["SUNANGLE"]  = input_asdf["roman"]["meta"]["ephemeris"]["sun_angle"]
    #exposure_identity["MOONANGL"]  = input_asdf["roman"]["meta"]["ephemeris"]["moon_angle"]
    #exposure_identity["EARTHANGL"] = input_asdf["roman"]["meta"]["ephemeris"]["earth_angle"]
    exposure_identity["EXPSTART"]   = input_asdf["meta"]["exposure"]["start_time"].mjd
    exposure_identity["EXPEND"]     = input_asdf["meta"]["exposure"]["end_time"].mjd
    exposure_identity["EXPTIME"]    = input_asdf["meta"]["exposure"]["exposure_time"]
    exposure_identity["spatial_x"]   = input_asdf["meta"]["ephemeris"]["spatial_x"]
    exposure_identity["spatial_y"]   = input_asdf["meta"]["ephemeris"]["spatial_y"]
    exposure_identity["spatial_z"]   = input_asdf["meta"]["ephemeris"]["spatial_z"]
    exposure_identity["conversion_megajanskys"] = input_asdf["meta"]["photometry"]["conversion_megajanskys"]
    exposure_identity["conversion_megajanskys_uncertainty"] = input_asdf["meta"]["photometry"]["conversion_megajanskys_uncertainty"]

    try:
        exposure_identity["pixel_area"] = input_asdf["meta"]["photometry"]["pixel_area"]*((180/np.pi)*60*60)**2
    except Exception as e:
        print("Pixel area not found on header.")
        if exposure_identity["TELESCOP"].lower() == "roman":
            print("Assuming 0.11 arcsec for Roman/WFI")
            exposure_identity["pixel_area"] = 0.11**2

    exposure_identity["EXPSTART_ISOT"] = input_asdf["meta"]["exposure"]["start_time"].isot
    exposure_identity["SCA"]        = int(input_asdf["meta"]["instrument"]["detector"].replace("WFI",""))
    exposure_identity["BUNIT"]      = "DN/s" # input_asdf["roman"]["meta"]["photometry"]["flux_unit"]

    ############## Get the filter identity #######################
    try: 
        exposure_identity["FILTER_IDENTITY"] = rs.telescopes.get_filter(filter_name=exposure_identity["FILTER"],
                                                                                telescope=exposure_identity["TELESCOP"],
                                                                                instrument=exposure_identity["INSTRUME"],
                                                                                detector=detector_svo,
                                                                                verbose=verbose)
        
    except Exception as e:
        print(f"An error occurred while looking for the filter {exposure_identity['FILTER']}: {e}")
        print("The filter " + exposure_identity["FILTER"] + "/" + exposure_identity["TELESCOP"] +  "/" +  exposure_identity["INSTRUME"] + "/" + detector_svo + " was not found. Photometric calculations can be compromised.")
        print("Check FILTER keyword in the Science Headers and / or proceed with caution.")
        print("Check if ROSALIACACHE is defined in your environment variables.")
        exposure_identity["FILTER_IDENTITY"] = None
    ##############################################################

    # exposure_identity["PHYSPIX"] = telescope_class.get_physical_pixelsize(instrument=exposure_identity["INSTRUME"])
    exposure_identity["PIXSCALE"] = np.sqrt(exposure_identity["pixel_area"])

    # ------------- #
    data = []
    gwcs = []
    astropywcs = []
    from astropy.wcs import WCS as astropy_wcs
    data.append(np.array(input_asdf["data"]))
    gwcs.append(input_asdf["meta"]["wcs"])
    astropywcs.append(astropy_wcs(input_asdf["meta"]["wcs"].to_fits()[0]))

    exposure_identity["DATA"] = data[0]
    exposure_identity['DATA_SHAPE'] = data[0].shape
    exposure_identity["GWCS"] = gwcs[0]
    exposure_identity["ASTROPYWCS"] = astropywcs[0]
    exposure_identity["RA_PNT"] =  input_asdf["meta"]['pointing']['ra_v1']
    exposure_identity["DEC_PNT"] =  input_asdf["meta"]['pointing']['dec_v1']
    exposure_identity["PA"] = input_asdf["meta"]['pointing']["pa_aperture"] - 60
    exposure_identity["FILETYPE"] = "ASDF"
    exposure_identity["SCIEXTS"] = int(input_asdf["meta"]["instrument"]["detector"].replace("WFI",""))
    return(exposure_identity)



def exposure_inspector_fits(input_name, verbose=False, lite=False):
    from astropy.wcs import WCS

    exposure_identity = {}

    # Setting up keywords to store the info from the file
    exposure_identity["FILENAME"] = input_name

    keywords_ext0 = ["TELESCOP", "INSTRUME", "DETECTOR", "RA_TARG", "DEC_TARG", "SUNANGLE",
                     "SUN_ALT", "BUNIT",
                     "EXPSTART", "EXPEND", "EXPTIME", "MOONANGL", "DRIZCORR",
                     "PHOTCORR"]

    keywords_ext1 = ["BUNIT", "PHOTFLAM", "PHOTPLAM"]

    input_fits = fits.open(input_name)

    for keyword_i in keywords_ext0:
        try:
            exposure_identity[keyword_i] = input_fits[0].header[keyword_i]
        except:
            if verbose: print(rs.plots.style.YELLOW + "WARNING: KEYWORD " + keyword_i + " not found in ext 0" + rs.plots.style.RESET)
            if verbose: print(rs.plots.style.YELLOW + "Setting to None" + rs.plots.style.RESET)

    for keyword_i in keywords_ext1:
        try:
            exposure_identity[keyword_i] = input_fits[1].header[keyword_i]
        except:
            if verbose: print(rs.plots.style.YELLOW + "WARNING: KEYWORD " + keyword_i + " not found in ext 1" + rs.plots.style.RESET)
            if verbose: print(rs.plots.style.YELLOW + "Setting to None" + rs.plots.style.RESET)

    # Get the exposure time EXPSTART
    from astropy.time import Time
    t = Time(exposure_identity["EXPSTART"], format='mjd', scale='utc')
    exposure_identity["EXPSTART_ISOT"] = t.isot

    if exposure_identity["TELESCOP"] == "HST" or exposure_identity["TELESCOP"]=="Hubble":
        telescope_class = rs.telescopes.Hubble
        try: 
            exposure_identity["PA"] = input_fits[1].header["PA_APER"]
        except:
            print("Warning: HST image - PA_APER not found.")




    if exposure_identity["TELESCOP"] == "Roman" or exposure_identity["TELESCOP"] == "ROMAN" or exposure_identity["TELESCOP"]=="RST" or exposure_identity["TELESCOP"]=="NGRST":
        telescope_class = rs.telescopes.Roman
        exposure_identity["PA"] = input_fits[0].header["PA"]

        SCAs = []
        for i in range(len(input_fits)-1):
            SCAs.append(input_fits[i+1].header["SCA"])
        exposure_identity["SCA"] = SCAs

    if exposure_identity["TELESCOP"] == "CSST":
        telescope_class = rs.telescopes.CSST
        exposure_identity["PA"] = input_fits[0].header["PA"]

    if exposure_identity["TELESCOP"] == "SPHEREx":
        telescope_class = rs.telescopes.SPHEREx
        exposure_identity["PA"] = input_fits[0].header["PA"]

    if exposure_identity["TELESCOP"] == "ARRAKIHS":
        telescope_class = rs.telescopes.ARRAKIHS
        exposure_identity["PA"] = input_fits[0].header["PA"]

    # If this an flc image ?
    exposure_identity["HST_TYPE"] = "GEN"
    try:
        bunit = exposure_identity["BUNIT"]
        if (exposure_identity["DRIZCORR"] == "PERFORM") & (exposure_identity["BUNIT"] == "ELECTRONS"):
            exposure_identity["HST_TYPE"] = "FLT"

        if (exposure_identity["DRIZCORR"] == "COMPLETE") & (exposure_identity["BUNIT"] == "ELECTRONS/S"):
            exposure_identity["HST_TYPE"] = "DRZ"

    except:
        if verbose>1: print(rs.plots.style.YELLOW + "BUNIT not found!" + rs.plots.style.RESET)
        if (exposure_identity["HST_TYPE"] != "DRZ") or (exposure_identity["HST_TYPE"] != "FLT"):
            exposure_identity["HST_TYPE"] = "GEN"




    # Get the right filter. 
    if "FILTER1" in input_fits[0].header: 
        if "CLEAR" not in input_fits[0].header["FILTER1"]:
            filter = input_fits[0].header["FILTER1"]
    if "FILTER2" in input_fits[0].header: 
        if "CLEAR" not in input_fits[0].header["FILTER2"]:
            filter = input_fits[0].header["FILTER2"]
    else:
        try: 
            filter = input_fits[0].header["FILTER"]
        except: 
            print("ERROR! The FITS does not have a FILTER keyword in the header of EXT 0. ")
    exposure_identity["FILTER"] = filter

    ############## Get the filter identity #######################
    try: 
        exposure_identity["FILTER_IDENTITY"] = rs.telescopes.get_filter(filter_name=exposure_identity["FILTER"],
                                                                            telescope=exposure_identity["TELESCOP"],
                                                                            instrument=exposure_identity["INSTRUME"],
                                                                            detector=exposure_identity["DETECTOR"],
                                                                            verbose=False)
        
    except:
        print("The filter " + exposure_identity["FILTER"] + "/" + exposure_identity["TELESCOP"] +  "/" +  exposure_identity["INSTRUME"] + "/" + exposure_identity["DETECTOR"] + " was not found. Photometric calculations can be compromised.")
        print("Check FILTER keyword in the Science Headers and / or proceed with caution.")
        exposure_identity["FILTER_IDENTITY"] = None
    ##############################################################

    # Get pixel size
    # exposure_identity["PHYSPIX"] = telescope_class.get_physical_pixelsize(instrument=exposure_identity["INSTRUME"])
    # exposure_identity["PIXSCALE"] = telescope_class.get_pixscale(instrument=exposure_identity["INSTRUME"])

    # Find which extensions are SCI

    # Emancipate this as a separate program.
    # Find the central coordinates of the Multiextension fits.

    data = []
    data_shape = []
    astropywcs = []
    science_extension_hdulist = []
    header_list = []
    exposure_identity["SCIEXTS"] = rs.utils.detect_sci_extensions(input_name)
    
    # If LITE, fill this anyways.
    for sci_ext_i in exposure_identity["SCIEXTS"]:
        data_shape.append(input_fits[sci_ext_i].data.shape)
        header_i = input_fits[sci_ext_i].header
        header_i["EXTNAME"] = "SCI"
        header_i["SCA"] = sci_ext_i      
        # print("Hey!")
        # print(input_fits[sci_ext_i].header) 
        header_list.append(input_fits[sci_ext_i].header)
        astropywcs_i = WCS(header=input_fits[sci_ext_i], fobj=input_fits, naxis=2)
        astropywcs.append(astropywcs_i)
    exposure_identity["HEADERS"] = header_list
    exposure_identity["DATA_SHAPE"] = data_shape
    exposure_identity["ASTROPYWCS"] = astropywcs
    exposure_identity["PIXSCALE"] = np.abs(astropywcs[0].proj_plane_pixel_scales()[0])

    if exposure_identity["HST_TYPE"] == "FLT":
        photflam = exposure_identity["PHOTFLAM"]*u.erg*u.cm**-2/u.AA
        photplam = exposure_identity["PHOTPLAM"]*u.AA
        pixscale = exposure_identity["PIXSCALE"]
        exposure_identity["pixel_area"] = (pixscale.to("arcsec").value)**2

        exposure_identity["conversion_megajanskys"] = rs.hst.hst_conversion_mjysr(photflam, photplam, pixscale)
        exposure_identity["conversion_megajanskys_uncertainty"] = 0 
        
        exposure_identity["SCA"] = np.linspace(1, len(exposure_identity["SCIEXTS"]), len(exposure_identity["SCIEXTS"]), dtype="int32").tolist()

    # If not lite, do one more loop with the data to make a swarp coadd.
    if not "RA_TARG" in exposure_identity:
        lite = False
        print("RA_TARG and DEC_TARG keywords not present in header")
        print("Enabling mosaic generator to find the central coordinates of the image")

    if not "PA" in exposure_identity:
        wcs = exposure_identity["ASTROPYWCS"][0]
        exposure_identity["PA"] = np.arctan2(-wcs.wcs.cd[1, 0], wcs.wcs.cd[1, 1])*180.0/np.pi


    if not lite: # Avoid generating the mosaic header.
        for sci_ext_i in exposure_identity["SCIEXTS"]:
            #data_shape.append(input_fits[sci_ext_i].data.shape)
            science_extension_hdulist.append(input_fits[sci_ext_i])
            data.append(input_fits[sci_ext_i].data)
            #astropywcs.append(astropy_wcs.WCS(input_fits[sci_ext_i].header, input_fits))

        exposure_identity["DATA"] = data
        #exposure_identity["DATA_SHAPE"] = data_shape
        #exposure_identity["ASTROPYWCS"] = astropywcs

        data, reference_header = rs.mosaics.generate_mosaic(exposure_identity["DATA"], 
                                                            exposure_identity["ASTROPYWCS"], 
                                                            resolution=None)


        exposure_identity["RA_PNT"]  = reference_header["CRVAL1"]
        exposure_identity["DEC_PNT"] = reference_header["CRVAL2"]
        exposure_identity["RA_TARG"]  = reference_header["CRVAL1"]
        exposure_identity["DEC_TARG"] = reference_header["CRVAL2"]
        exposure_identity["X_PNT"]  = reference_header["CRPIX1"]
        exposure_identity["Y_PNT"]  = reference_header["CRPIX2"]


    
    ################
    exposure_identity["FILETYPE"] = "FITS"

    return(exposure_identity)




######################################################
######################################################
######################################################

def combine_dicts(items: list[dict]) -> dict:
    """Combines a list of dictionaries sharing the same keys into a single

    dictionary.

    If a value is a list, its elements are concatenated; otherwise, the scalar
    value itself is appended to the list for that key.
    """
    # Guard against an empty list input
    if not items:
        return {}

    # Initialize empty list containers for each key found in the first dictionary
    combined: dict[str, list] = {key: [] for key in items[0]}

    # Iterate through all dictionaries in the list
    for d in items:
        for key in combined:
            val = d[key]
            # If the value is already a list, unpack/extend its contents
            if isinstance(val, list):
                combined[key].extend(val)
            # Otherwise, treat it as a scalar/atomic object and append it
            else:
                combined[key].append(val)

    return combined


def values_are_equal(v1, v2) -> bool:
    """Recursively checks if two values are equal, safely handling

    NumPy arrays, PyTorch/TensorFlow tensors, Pandas structures, and nested containers.
    """
    # 1. Check if both are the exact same instance in memory (fast-path)
    if v1 is v2:
        return True

    # 2. Check type matching (allow numeric scalar types to compare cleanly)
    if type(v1) is not type(v2) and not (
        isinstance(v1, (int, float, complex))
        and isinstance(v2, (int, float, complex))
    ):
        return False

    # 3. Handle NumPy Arrays
    if isinstance(v1, np.ndarray):
        return np.array_equal(v1, v2, equal_nan=True)

    # 4. Handle PyTorch Tensors (if torch is installed)
    if "torch" in type(v1).__module__:
        import torch

        if isinstance(v1, torch.Tensor):
            return (
                v1.shape == v2.shape
                and bool(torch.equal(v1, v2))
                or bool(torch.all(torch.isnan(v1) == torch.isnan(v2)))
            )

    # 5. Handle Pandas DataFrame / Series (if pandas is installed)
    if "pandas" in type(v1).__module__:
        import pandas as pd

        if isinstance(v1, (pd.DataFrame, pd.Series)):
            return v1.equals(v2)

    # 6. Handle nested Dictionaries
    if isinstance(v1, dict):
        if v1.keys() != v2.keys():
            return False
        return all(values_are_equal(v1[k], v2[k]) for k in v1)

    # 7. Handle nested Lists / Tuples
    if isinstance(v1, (list, tuple)):
        if len(v1) != len(v2):
            return False
        return all(values_are_equal(item1, item2) for item1, item2 in zip(v1, v2))

    # 8. Handle Sets
    if isinstance(v1, (set, frozenset)):
        return v1 == v2

    # 9. Fallback comparison wrapped with array check
    try:
        result = v1 == v2
        # If the result itself is an array or collection of bools
        if isinstance(result, np.ndarray):
            return bool(result.all())
        return bool(result)
    except (ValueError, TypeError):
        return False


def are_all_dicts_equal(dict_list: list[dict]) -> bool:
    """Compares all dictionaries in a list against the first element recursively."""
    if not dict_list:
        return True

    ref_dict = dict_list[0]
    return all(values_are_equal(d, ref_dict) for d in dict_list)


def longest_common_substring(strings: list[str]) -> str:
    """Finds the longest contiguous substring common to all strings."""
    if not strings:
        return ""

    shortest_str = min(strings, key=len)
    substr = shortest_str

    # Narrow down the substring until all items contain it
    for length in range(len(shortest_str), 0, -1):
        for start in range(len(shortest_str) - length + 1):
            candidate = shortest_str[start : start + length]
            if all(candidate in s for s in strings):
                return candidate
    return ""
