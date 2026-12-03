import numpy as np
import healpy as hp
import astropy.coordinates as c
import astropy.units as u
import re
import os

#Where is the data
path_data="/work/p19056/p19056strn/data_cano_pop/"
fn='/work/p19056/p19056strn/data_cano_pop/ebv_fin.npz'

#Exctinction map
#fn='ebv_fin.npz'
maps_mean = np.load(fn)['maps'].T
dbins = np.load(fn)['radius']

Rv, calib_avks_mean, calib_avks_std, calib_nhag89_mean,calib_nhag89_std,calib_nhw00_mean,calib_nhw00_std = [np.load(fn)['%s'%x] for x in ['Rv', 'calib_avks_mean', 'calib_avks_std', 'calib_nhag89_mean','calib_nhag89_std','calib_nhw00_mean','calib_nhw00_std']]

#Remove old data
os.system(f'rm {path_data}nh_doro24.txt')

# Load the coordinates data
reg_4=re.compile("-*\d{1}[.]\d{6}[eE]*[+-]*\d{2}")
with open(f"{path_data}lbd_coord_sim.txt","r") as f:
    data_lbd=re.findall(reg_4,f.read())

number_of_sources=int(len(data_lbd)/3)

l,b,dist=[],[],[]
for i in range(number_of_sources):
    l.append(float(data_lbd[3*i]))
    b.append(float(data_lbd[3*i+1]))
    dist.append(float(data_lbd[3*i+2]))

def nh_calc(l,b,dist):
    """Compute nh with the Doroshenko (2024) technique"""
    gpix = hp.ang2pix(256,l,b,lonlat=True)
    dist = [x * 1e3 for x in dist] #Conversion to parsec
    idx = np.minimum(dbins.searchsorted(dist),len(dbins)-1)
    ebv   = maps_mean[gpix,idx]
    # Use W00 abundances by default to calculate nH
    nh_conv_fac = calib_nhw00_mean[0]
    nh_add_err = calib_nhw00_mean[1]
    nh_rel_err = calib_nhw00_mean[2]
    nh = ebv*nh_conv_fac
    nhe = np.sqrt(nh_add_err**2+(nh*nh_rel_err)**2)
    return nh

nh_sources=nh_calc(l,b,dist)*1e21 #Nh in units of cm^-2
np.savetxt(f'{path_data}nh_doro24.txt', nh_sources, fmt='%.6e')
print('Nh computed with map of Doroshenko 2024')

#Example of usage of nh_calc
#pos1 = c.get_icrs_coordinates('GRO J1744-28') # get simbad coordinates for a source
#pos2 = c.get_icrs_coordinates('Aql X-1')
#pos2 = c.SkyCoord(pos2.ra,pos2.dec,distance=7000*u.pc,frame='fk5')
#pos1 = c.SkyCoord(pos1.ra,pos1.dec,distance=6000*u.pc,frame='fk5')
#gpos1 = pos1.transform_to(c.Galactic)
#gpos2 = pos2.transform_to(c.Galactic)
#l=[gpos1.l.deg]*1500000
#b=[gpos1.b.deg]*1500000
#dist=[6.0]*1500000
#nh_source=nh_calc(l,b,dist)
#print(nh_source)
