# Reference method; the personal absolute path is replaced with a fixture path.
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Feb 13 12:19:22 2024

@author: ashleybellas
"""

import numpy as np
from scipy.interpolate import RegularGridInterpolator
import xarray as xr


def LoadPresentDayJPLOceanMask(grid_lat, grid_lon):
    
    """
    Take input grid_lon and grid_lat
    Loads the JPL Ocean mask 
    Interpolates the Ocean mask onto the desired grid
    
    ***not yet set up to handle input lon grid that spans -180:180
    
    """
    # load
    path      = '/reference/JPL/'
    datafile  = xr.open_dataset(path+'JPLGRD grids 20250627105628/SALGRD_JPLmsc_all_land.nc')
    lat       = datafile['lat'].values
    lon       = datafile['lon'].values
    land_mask = datafile['land_mask'].values

    # get ocean mask from inverting land mask
    ocean_mask = np.copy(land_mask)
    ocean_mask[land_mask==0] = 1
    ocean_mask[land_mask==1] = 0
   
    # interpolate onto the desired grid
    interp_omask = RegularGridInterpolator((lat, lon), ocean_mask, bounds_error=False, fill_value=None)
    omaski       = interp_omask((grid_lat, grid_lon))
    
    # make binary
    omaski[omaski> 0.5] = 1
    omaski[omaski<=0.5] = 0

    return omaski
