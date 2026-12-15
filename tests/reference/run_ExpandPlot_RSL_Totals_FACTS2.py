#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Oct 14 13:52:04 2024

@author: ashleybellas

Plotting the VLM rate avged in time
VLM from GIA in constant in time
"""

import numpy as np
import glob
import os
import sys
from pathlib import Path
import pyshtools as pysh

import matplotlib.pyplot as plt
import matplotlib as mpl
import cartopy.crs as ccrs

# run from FACTS/FACTS2/fingerprints; helpers can also remain in their original locations
script_dir = Path(__file__).resolve().parent
sys.path.append(str(script_dir.parent.parent))
sys.path.append(str(script_dir.parent.parent/'loadinghistories'))

path       = 'data/'                         # totals files in fingerprints/data
loadpath   = '../loadinghistories2/data/'    # surface loading histories


from fun_ComputeEustaticSeaLevel import ComputeEustaticSeaLevel
from gauss_weights import gauss_weights

string1 = 'surfaceload_mice_1mmGMSL_'
ais_sources = ['A-Ap','Ap-B','B-C','C-Cp','Cp-D','D-Dp','Dp-E','E-Ep','Ep-F',
               'F-G','G-H','H-Hp','Hp-I','I-Ipp','Ipp-J','J-Jpp','Jpp-K','K-A']
gris_sources = ['NO','NW','NE','CW','CE','SW','SE']

casenames_loadfiles = ['Uniform_ais_basin_'+str(i).zfill(2)+'_'+source
                       for i,source in enumerate(ais_sources, start=1)]
casenames_SHfiles = ['ais_'+source for source in ais_sources]
casenames_loadfiles += ['Uniform_gris_basin_'+str(i).zfill(2)+'_'+source
                        for i,source in enumerate(gris_sources, start=1)]
casenames_SHfiles += ['gris_'+source for source in gris_sources]

# use only the final smoothed Rounce-footprint loads, not the older full-region polygons
glacier_prefix = string1+'UniformSmooth_Rounce_glaciers_'
for filename in sorted(glob.glob(loadpath+glacier_prefix+'*_xyt.npz')):
    name = os.path.basename(filename)
    source = name[len(glacier_prefix):-len('_xyt.npz')]
    casenames_loadfiles.append(name[len(string1):-len('_xyt.npz')])
    casenames_SHfiles.append('glaciers_'+source)


#%% initialize figure 
plt.rcParams['figure.dpi'] = 600
plt.rcParams['savefig.dpi'] = 600
plt.rcParams.update({'font.size': 10})

# colormap
cmap = plt.cm.seismic
cmap.set_bad(color=(0,0,0,0))
levels = np.arange(-2., 2.1, 0.1)
norm = mpl.colors.BoundaryNorm(levels, ncolors=cmap.N, clip=False)

budget_terms = ['ais','gris','glaciers']
for budget_term in budget_terms:
    case_indices = [i for i,casename in enumerate(casenames_SHfiles)
                    if casename.startswith(budget_term+'_')]

    # plot only responses already copied from gyre; do not use totals.temp
    missing = [casenames_SHfiles[i] for i in case_indices
               if not os.path.isfile(path+'totals.'+casenames_SHfiles[i])]
    if missing:
        print('Not yet available: '+', '.join(missing))
    case_indices = [i for i in case_indices
                    if os.path.isfile(path+'totals.'+casenames_SHfiles[i])]
    if len(case_indices)==0:
        print('No totals files available for '+budget_term+'.')
        continue

    ncols = min(4,len(case_indices))
    nrows = int(np.ceil(len(case_indices)/ncols))
    # Unused panels in the original rectangular layout are hidden below.
    fig, axes = plt.subplots(nrows, ncols,               # the product must equal len(flist))
                             figsize=(20, 2.4*nrows), squeeze=False,
                             subplot_kw={'projection': ccrs.Robinson(central_longitude=180)}
    )
    axes = axes.flatten()

    fig.suptitle(budget_term.upper()+': RSL fingerprints')
    fig.subplots_adjust(bottom=0.16, top=0.92, hspace=0.25)

    #%% loop cases 
    for i, icase in enumerate(case_indices):
        casename = casenames_SHfiles[icase]
    
        if casename is not None:
        # load time from surface load file 
            loadfile = np.load(loadpath+string1+casenames_loadfiles[icase]+'_xyt.npz')
            time     = loadfile['t']
        
            #%% load GRD response SH coefficients
        
            # read file ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            file0 = path+'totals.'+casename
            f0    = open(file0,"r").readlines()
            lmax  = 101
            n     = int(lmax*(lmax+1)/2)
            Cg    = np.zeros((time.size,lmax,lmax))
            Sg    = np.zeros((time.size,lmax,lmax))
            Cvz   = np.zeros((time.size,lmax,lmax))
            Svz   = np.zeros((time.size,lmax,lmax))
        
            kk=0
            for ii in range(time.size):
                # read two empty lines
                for jj in range(2):
                    kk+=1
                # read line with t= nepoch
                t       = int(f0[kk].split('=')[1])-1
                print('Loaded SH coefficients for t=%i.' % t)
                kk+=1
                # read SH coeffs on each epoch
                for nn in range(n):
                    l          = int(f0[kk].split('   ')[1])
                    m          = int(f0[kk].split('   ')[2])
                    Cg[t,l,m]  =     f0[kk].split('   ')[3]
                    Sg[t,l,m]  =     f0[kk].split('   ')[4]
                    Cvz[t,l,m] =     f0[kk].split('   ')[5]
                    Svz[t,l,m] =     f0[kk].split('   ')[6]
                    kk+=1
                
            # add back rot. pot. to get gsl from geoid (e.g., Tamisiea 2011, see Appendix)
            Cg[:,2,1] *=2.06865
            Sg[:,2,1] *=2.06865
        
            #%% apply some modest smoothing (resonance caused by lmax=100)
        
            r             = 300    # smoothing radius in [km]
            wl  = gauss_weights(hw=r, LMAX=lmax-1, CUTOFF=1e-5)
            for ll in range(lmax):
                Cg[:,ll,:] *= wl[ll]
                Sg[:,ll,:] *= wl[ll]
                Cvz[:,ll,:] *= wl[ll]
                Svz[:,ll,:] *= wl[ll]
        
        
            #%% SH expand
        
            a = 6371.*1.e3                                                  # Earth radius  (m)
            print('Expanding GRD fields with Earth radius in m')
        
            nt=1
            # concatenate Clm and Slm into Ylm
            # gsl
            Yg  = np.vstack((np.expand_dims(Cg[nt,:,:],axis=0),np.expand_dims(Sg[nt,:,:],axis=0)))
            # vz
            Yvz = np.vstack((np.expand_dims(Cvz[nt,:,:],axis=0),np.expand_dims(Svz[nt,:,:],axis=0)))
        
            # create SHcoeff class from array data 
            gsl_lm = pysh.SHCoeffs.from_array(Yg, csphase=1)
            vz_lm  = pysh.SHCoeffs.from_array(Yvz,csphase=1)
        
            # expand SH coeff class
            gsl_xy = gsl_lm.expand()
            vz_xy  = vz_lm.expand()
        
            # extract data array and coordinates and apply scaling
            gsl_map           = a*gsl_xy.data
            vz_map            = a*vz_xy.data
            lat               = gsl_xy.lats()
            lon               = gsl_xy.lons()
            grid_lon,grid_lat = np.meshgrid(lon,lat)
    
        
            #%% compute mass conserving term 
            # this ensures the difference in volume contained between the sea surface and the ocean floor is equal to the difference in water volume on land 
        
            print('WARNING: gsl & dz must have units [m], and the loadfile must have units m of ice for function: ComputeEustaticSeaLevel.')
            c    = ComputeEustaticSeaLevel(loadfile, gsl_map, vz_map, grid_lon, grid_lat, nt)
        
            gsl_map += c
        
            rsl_map  = gsl_map - vz_map
        
        
            #%% plot
            # convert the plotted solution from m to mm; mass conservation above uses m
            rsl_map_mm = 1.e3*rsl_map
        
            ax = axes[i]
            ax.set_global()
            ax.set_facecolor('lightgray')
            ax.coastlines(resolution='110m', linewidth=0.5, color='black')
    
            gl = ax.gridlines(draw_labels=False, linewidth=0.3, color='white', linestyle='-')
            gl.xlocator = mpl.ticker.FixedLocator(np.arange(-180, 181, 30))
            gl.ylocator = mpl.ticker.FixedLocator(np.arange(-90, 91, 30))
    
            cs = ax.pcolormesh(grid_lon, grid_lat, rsl_map_mm, transform=ccrs.PlateCarree(),
                               cmap=cmap, norm=norm, shading='auto')
    
            ax.set_title(casename[len(budget_term)+1:])
        
            #%% if casename==None, plot empty map 
        else:
        
            ax = axes[i]
            ax.set_global()
            ax.set_facecolor('lightgray')
            ax.coastlines(resolution='110m', linewidth=0.5, color='black')
    
            gl = ax.gridlines(draw_labels=False, linewidth=0.3, color='white', linestyle='-')
            gl.xlocator = mpl.ticker.FixedLocator(np.arange(-180, 181, 30))
            gl.ylocator = mpl.ticker.FixedLocator(np.arange(-90, 91, 30))
    
            cs = ax.pcolormesh(grid_lon, grid_lat, np.zeros((lat.size,lon.size)), transform=ccrs.PlateCarree(),
                               cmap=cmap, norm=norm, shading='auto')
    
            ax.set_title(casename[len(budget_term)+1:])

    for ax in axes[len(case_indices):]:
        ax.set_visible(False)

    # shared colorbar
    cbar_ax = fig.add_axes([0.15, 0.08, 0.7, 0.02])
    cbar = fig.colorbar(cs, cax=cbar_ax, orientation='horizontal',
                        extend='both', ticks=np.arange(-2., 2.1, 1.))
    cbar.set_label('mm of local change per mm of GMSL')

    plt.savefig('plots/fprints_grd_FACTS2_RSL_'+budget_term+'.jpeg', bbox_inches='tight', format='jpeg')

plt.show()
