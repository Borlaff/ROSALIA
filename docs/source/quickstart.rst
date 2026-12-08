Quickstart
============

How do I access Roman Space Telescope images?
------------------------------------------------
..
  Example of link `CNN <http://cnn.com>`_

Roman Space Telescope images are stored in the Mikulski Archive for Space Telescopes (MAST) and can be accessed through the `MAST Portal <https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html>`_ or through the `MAST API <https://mast.stsci.edu/api/v0/>`_. The MAST portal allows you to search for images by target name, coordinates, or proposal ID. The MAST API allows you to programmatically access the data and download it in bulk. However, the Wide Field Instrument (WFI) images are extremely bulky (1.6 Gb per exposure), so it is recommended to access them through the Roman Nexus, which is a cloud-based platform that allows you to analyze Roman Space Telescope images without downloading them. The Roman Research Nexus is accessible through the `Roman Research Nexus <https://roman.science.stsci.edu/>`_.

Either in Nexus or in your local machine, you can use `astroquery.mast <https://docs.astropy.org/projects/astroquery/en/latest/mast/mast.html>`_ to access the MAST archive and access Roman Space Telescope images. With ROSALIA, you can access the images without downloading them directly. Here is an example of how to access Roman Space Telescope images using ROSALIA:

First we import the necessary libraries:


.. code-block:: python
       import rosalia as rs
       import pixel_clarity as pc 
       import matplotlib.pyplot as plt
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

The result from `rs.mast.query.roman_query` is a list of astropy.table.Table objects. Tables contain information about all the detectors in a single Roman Space Telescope exposure. Each element of the list corresponds to all the detector readouts in each exposure. Each row of the table represents a different detector within that exposure. ROSALIA's rs.exposure class allows to access the data in each *exposure*. To access the data, just call the rs.exposure class with the table and the index of the exposure you want to access. For example, to access the first exposure in the list, we can do:


.. code-block:: python
       exposure = rs.exposure(products[0])


.. code-block:: python
       # Save the exposure data to a memory-mapped FITS file. 
       # This is useful for large files, as it allows you to work with the data without loading the entire file into memory.
       hdul = exposure.save_lvl2("carina_nebula_lvl2.fits", memmap=True)

.. code-block:: python
       # Display the data using Pixel Clarity. You can adjust the colormap, scale, limits, and whether to match the sky background.
       pc.show(hdul, cmap="RdBu_r", scale="log", limits="99.5", match_sky="off")


