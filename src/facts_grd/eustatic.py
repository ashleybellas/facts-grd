"""Ashley Bellas-Manley's supplied mass-conservation calculation.

All numerical expressions, comments and the original function notes are
preserved. Only the ocean-mask dependency is supplied explicitly so that
no private directory layout is required by the installed package.
"""

import numpy as np


def ComputeEustaticSeaLevel(loadfile, geoid, dz, grid_lon, grid_lat, nt, *, ocean_mask_loader):
    """
    Computes eustatic sea level (eqn. 26 in A,Wahr&Zhong2013)
        
    IN:
        case : string
            the case for which the loading history should be read in
        geoid: ndarray
            the SH expansion of geoid total results from Gerou's Fortran code
        dz : ndarray
            The SH expansion of uplift total results from Gerou's Fortran code
        grid_lon, grid_lat : ndarray
            coordinates on which the uplift & geoid were SH expanded in degrees

    OUT:
        c: vector
            eustatic sea level total change 
    
    
    ***hard coding to consider nt=1 only 
    """     
    
    # load the loading history
    data        = loadfile
    total_load  = data['load']
    # lat1        = data['lat']
    # lon1        = data['lon']
    # time        = data['t']

    ### eqn (26): c = 1/Aocn * (-Mice/rho_w - integral( (g - dz) * ocnmask * dOhm))    *changed dOhm to dA below (units don't work otherwise)

    # -------------------------
    # first term:
    # -------------------------
    # -Mice/Aocn/rho_w = -rho_i*vol_ice/Aocn/rho_w = -rho_i*(-D_static_ocn)/rho_w = rho_i*D_static_ocn/rho_w, where *Mice is the change in ice mass after time t
    rho_w          = 1000.                  # [kg/m^3]
    rho_i          =  917.

    # total change in static ocean load, or (-1)x the total change in ice vol distributed over Aocn
    D_static_ocn = np.median(total_load[nt,:,:]) - np.median(total_load[0,:,:])         # static ocn load in [m] of ice
    c1           = rho_i*D_static_ocn/rho_w                                                     # [m]
    print('c1=', c1)

    # -------------------------
    # second term
    # -------------------------
    # convert to vectors in radians
    lat  = grid_lat[:,0]*np.deg2rad(1)
    lon  = grid_lon[0,:]*np.deg2rad(1)
    dlat = np.abs(lat[0]-lat[1])
    dlon = np.abs(lon[1]-lon[0])

    # load ocean mask on same grid as inputs geoid & dz
    omask = ocean_mask_loader(grid_lat,grid_lon)
    
    dA   = 1.*dlat * 1.*np.cos(grid_lat*np.deg2rad(1))*dlon * omask     
    Aocn = np.sum(dA)
    c2   = np.sum( -(geoid - dz) * dA) / Aocn   # replaced dOhm with dA
    print('c2=', c2)

    c = c1 + c2        #[m]

    return c
