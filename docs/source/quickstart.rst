Quickstart
============

How can I access Roman Space Telescope images?
------------------------------------------------
..
  Example of link `CNN <http://cnn.com>`_

Roman Space Telescope images are stored in the Mikulski Archive for Space Telescopes (MAST) and can be accessed through the `MAST Portal <https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html>`_ or through the `MAST API <https://mast.stsci.edu/api/v0/>`_. The MAST portal allows you to search for images by target name, coordinates, or proposal ID. The MAST API allows you to programmatically access the data and download it in bulk. However, the Wide Field Instrument (WFI) images are extremely bulky (1.6 Gb per exposure), so it is recommended to access them through the Roman Nexus, which is a cloud-based platform that allows you to analyze Roman Space Telescope images without downloading them. The Roman Research Nexus is accessible through the `Nexus Portal <https://roman.science.stsci.edu/>`_.

Either in Nexus or in your local machine, you can use `astroquery.mast <https://docs.astropy.org/projects/astroquery/en/latest/mast/mast.html>`_ to access the MAST archive and access Roman Space Telescope images. To ease access to large amount of data, *ROSALIA* has a series of built utilities that you can use to access MAST in an straightforward way. Note that to use *ROSALIA* Python package first you will need to install it. Please follow the instructions in `Installation <https://rosalia.readthedocs.io/en/latest/installation.html>`_. 

Once *ROSALIA* is installed, we will open a import the necessary libraries:

.. code-block:: python

       import rosalia as rs # pip install rosalia-wfi
       import pixel_clarity as pc # pip install pixel-clarity
       import astropy.units as u 
       from astropy.coordinates import SkyCoord

Then we define the coordinates of the target we want to search for. In this example, we will search for images of the Carina Nebula:


.. code-block:: python

       carina_nebula = SkyCoord(ra=159.2458*u.deg, dec=-58.6167*u.deg, frame='icrs')
              
We can then use the `rs.mast.query.roman_query` function to search for Roman Space Telescope images of the Carina Nebula. We can specify the coordinates and a search radius in degrees:


.. code-block:: python

       products = rs.mast.query.roman_query(coordinates=carina_nebula,
                                            radius=0.25*u.deg,
                                            file_suffix="_cal")     

The result from ``rs.mast.query.roman_query`` is a list of astropy.table.Table objects. Tables contain information about all the detectors in a single Roman Space Telescope exposure. Each element of the list corresponds to all the detector readouts in each exposure. Each row of the table represents a different detector within that exposure. ROSALIA's rs.exposure class allows to access the data in each *exposure*. To access the data, just call the rs.exposure class with the table and the index of the exposure you want to access. For example, to access the first exposure in the list, we can do:


.. note::

       The previous step can take some time, specially on the first days of the Roman Space Telescope open archive.
       Alternatively, you can query using a file set name and file suffix. For example:

       .. code-block:: python

              products = rs.mast.query.roman_query(fileSetName="r0105901001001003002_*_wfi*_f106", file_suffix="_cal")
       
       This is faster than querying by coordinates, but you need to know the file set name in advance.
       The file set name can be found in the MAST portal or by using the MAST API. 
        
       Visit the `MAST Archive <https://mast.stsci.edu/search/ui/#/roman_wfi>`_ for more information on how to query the MAST archive for Roman Space Telescope images.


The result of a Roman Query performed with ROSALIA will be a list of Astropy tables. Each element of the list corresponds to one exposure. Each exposure contains several detectors, which are contained inside each row of the table.  Once that we have performed the query, we can access the data in each exposure using the rosalia.exposure class. By doing ``rs.exposure(products[0])``, we are accessing the arrays from the first exposure in the list:

.. code-block:: python

       exposure = rs.exposure(products[0])

*ROSALIA* operates exposure by exposure. You can loop any process for all exposures that you need. 

The Python object ``rosalia.exposure`` contains all the information needed by the *ROSALIA* pippeline to process the data. For example, the ``exposure.data`` attribute contains the data for each detector in the exposure. ``exposure.ASTROPYWCS`` contains the ``astropy.wcs.WCS`` object for each detector in the exposure. Methods like ``exposure.straylight`` and ``exposure.zodiacal`` calculate the stray-light and Zodiacal light background layers respectively.  For now, we will only visualize the data using Pixel Clarity. To do that, we can use the ``exposure.save_lvl2`` method to save the data to a memory-mapped HDU file. This is useful for large files, as it allows you to work with the data without loading the entire file into memory. 

.. code-block:: python

    # Save the exposure data to a memory-mapped FITS file. 
    # This is useful for large files, as it allows you to work with the data without loading the entire file into memory.
    hdul = exposure.save_lvl2()

Finally, we can visualize the data using Pixel Clarity. The ``pc.show`` function allows you to display the data with various options for colormap, scale, limits, and whether to match the sky background. In this example, we will use a logarithmic scale and a colormap of RdBu_r. We will also set the limits to 99.5% and turn off sky background matching:

.. code-block:: python

       # Display the data using Pixel Clarity. You can adjust the colormap, scale, limits, and whether to match the sky background.
       pc.show(hdul, cmap="RdBu_r", scale="log", limits="99.5", match_sky="off")

       # Use this if you are outside a Jupyter notebook to keep the plot open. In a Jupyter notebook, the plot will be displayed automatically.
       pc.popup(hdul, cmap="RdBu_r", scale="log", limits="99.5", match_sky="off")

.. image:: ../../images/example_pixel_clarity.png
  :width: 700
  :alt: Example of access to Carina Nebula Roman Space Telescope images using ROSALIA and Pixel Clarity. The image shows the Carina Nebula in the F184 filter, with a logarithmic scale and a colormap of RdBu_r. The sky background has not been matched, so the image shows the raw data.

Congratulations! You have successfully accessed Roman Space Telescope images using ROSALIA and visualized them with Pixel Clarity. You can now explore the data further, analyze it, and apply various processing techniques to extract scientific information from the images. 