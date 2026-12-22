# ===============================================================
#  RTSOS – Radiative Transfer model based on Successive Orders of Scattering
#  Copyright (C) 2025  Pengwang Zhai, University of Maryland Baltimore County
#
#  Licensed under the Creative Commons Attribution–NonCommercial 4.0
#  International License (CC BY-NC 4.0).
#  You may use, modify, and share this code for research and
#  educational purposes with proper attribution.
#  Commercial use requires written permission from the author.
#
#  Full license: https://creativecommons.org/licenses/by-nc/4.0/
#  Contact: Pengwang Zhai  |  [pwzhai@umbc.edu]
# ===============================================================

import numpy as np
import random
import sys
from pace_input_io import input_filename, write_batch_input

def ocean_input_writer(filestrbase,ipss,iocean, *, batch_id='ocean', case_id=1,
                       output_dir='.', simulator_version='unrecorded'):
    # filestrbase is retained as a human-readable description in HDF5 inputs.
    # Batch filenames depend only on caller-assigned IDs, never wind or fwc.
    if input_format.lower().lstrip('.') in ('h5', 'hdf5', 'hdf', 'nc', 'nml'):
        parameters = {
            'Wind_Speed': wndspd,
            'Solar_Zenith_Angle': theta0,
            'wv_pace_ref': wv_pace_ref,
            'tau_ref_hi': tau_ref_hi,
            'height_particle_hi': Height_Particle_hi,
            'height_particle_variance_hi': Height_Variance_Particle_hi,
            'tau_ref_low': tau_ref_low,
            'height_particle_low': Height_Particle_low,
            'height_particle_variance_low': Height_Variance_Particle_low,
            'Aerosol_Model': Aerosol_Model[iaerosol],
            'Aerosol_FMF': AeroFMF,
            'Relative_Humidity': RH[irh],
            'OCEAN_CASE_SELECT': bottom_case_select[iocean],
            'albedo_ground': albedo_ground,
            'water_depth_max': water_depth_max,
            'chla': chla[ichla],
            'phytoplankton_index_refraction': phytoplankton_index_refraction,
            'phytoplankton_spectral_slope': phytoplankton_spectral_slope,
            'sediment_sample_num': sediment_sample_num,
            'sediment_spectral_slope': sediment_spectral_slope,
            'sediment_concentration': sediment_concentration,
            'adg440': adg440,
            'bbp660_BackscatterCoeff': bbp660_BackscatterCoeff,
            'Bp660_BackscatterFraction': Bp660_BackscatterFraction,
            'Sdg': Sdg,
            'Sbp': Sbp,
            'S_Bp': S_Bp,
            'ncolinput': ncolinput,
            'nquadainput': nquadainput,
            'nquadoinput': nquadoinput,
            'MAXMORDINPUT': MAXMORDINPUT,
            'NTHETAV': NTHETAV,
            'NPHIV': NPHIV,
            'CHLA_HOMOGENEITY': chla_homogeneity,
            'OCEAN_RAMAN_FLAG': ocean_raman_flag,
            'OCEAN_FCHLA_FLAG': ocean_fchla_flag,
            'OCEAN_FCDOM_FLAG': ocean_fcdom_flag,
            'ap_select': ap_select,
            'MONOCHROMATIC_FLAG': monochromatic_flag,
            'hyspectral_flag': hyspectral_flag,
            'NonPhotochemicalQuenching_FLAG': npq_flag,
            'OCEAN_PHMX_ONE': ocean_phmx_one,
            'ATMOS_ZERO': atmos_zero,
            'SUN_GLINT_FLAG': SUNGLINT_INPUT,
            'gas_abs_flag': gas_abs_flag,
            'OZONE_COLUMN_DobsonUnit': OZONE_COLUMN,
            'H2O_COLUMN': H2O_COLUMN,
            'NO2_COLUMN_DobsonUnit': NO2_COLUMN,
            'Pressure_Surface_mb': pressure_surface,
            'WAVEBAND_SEG_FLAG': wv_seg_flag,
            'AirSensor_Height': AirSensor_Height,
            'pss_flag': pss_flag[ipss],
            'Aux_Dir': aux_dir,
            'Atmos_Dir': gas_absorption_coeff_dir,
            'CFILE_AP': atmos_profile_filename,
            'Aerosol_Phasematrix_File_Hi': aerosol_phasematrix_file_hi,
            'Aerosol_Phasematrix_File_Low': aerosol_phasematrix_file_low,
        }
        fileinput, fileoutput = write_batch_input(
            parameters, batch_id=batch_id, case_id=case_id, input_format=input_format,
            output_dir=output_dir, wind_vector=wind_vector,
            use_user_whitecap_fraction=use_user_whitecap_fraction,
            whitecap_fraction=whitecap_fraction, description=filestrbase,
            simulator_version=simulator_version,
        )
        print(f'Input: {fileinput}\nOutput: {fileoutput}')
        return str(fileinput)
    # Heritage text retains its historical naming and positional layout.
    if wind_vector is not None:
        wind_x, wind_y = wind_vector
        filestrbase += f'_wind_{wind_x:.8g}_{wind_y:.8g}'
    fileinput, filestrbase = input_filename(filestrbase, input_format, use_user_whitecap_fraction, whitecap_fraction)
    f = open(fileinput, 'w')
    f.write("%f" % wndspd + '        #wind speed \n')
    f.write("%f" % theta0+ '       #THETA0 in degrees \n')
    f.write("%f" % wv_pace_ref + '        #WV_PACE_REF \n')
    f.write("%f" % tau_ref_hi + '        #top layer aerosol TAU_REF \n')
    f.write("%f" % Height_Particle_hi + '    # top layer scatteror height \n')
    f.write("%f" % Height_Variance_Particle_hi + '    # top layer scatteror height variance \n')
    f.write("%f" % tau_ref_low + '        #lower layer aerosol TAU_REF \n')
    f.write("%f" % Height_Particle_low + '    # lower layer scatteror height \n')
    f.write("%f" % Height_Variance_Particle_low + '  # lower layer scatteror height variance \n')
    f.write("%d" % Aerosol_Model[iaerosol]+ '  #IAEROSOL=-99,-98,-1,1,20. -99 read aerosol pmhx in from file; -98 read water cloud phmx from file; -1 Ahmad model with flexbile RH and FMF; 1-10 is Shettle and Fenn, 11-20 is Ahmad model \n')
    f.write("%f" % AeroFMF + '        #Aerosol fine mode fraction, only used when Aerosol_Model[iaerosol]==-1 \n')
    f.write("%f" % RH[irh]+ '        #Relative Humidity IRH=1,8, RH=[0.30,0.50,0.70,0.75,0.80,0.85,0.90,0.95] \n')
    f.write("%d" % bottom_case_select[iocean] + '   #bottom_case_select, case -200-203 Land; 0(atmosphere only), case 1 [Chla] parameterization, case 2 [Chla]+Sediment, case 3: seven parameter model\n')
    f.write("%f" % albedo_ground + '   #albedo_ground \n')
    f.write("%f" % water_depth_max + '   #water_depth_max \n')
    f.write("%f" % chla[ichla] + '        #CHLa \n')
    f.write("%f" % phytoplankton_index_refraction + '        #PHYTOPLANKTON_INDEX_REFRACTION \n')
    f.write("%f" % phytoplankton_spectral_slope + '        #PHYTOPLANKTON_SPECTRAL_SLOPE\n')
    f.write("%d" % sediment_sample_num + '        #sediment_sample_num 1-27 \n')
    f.write("%f" % sediment_spectral_slope + '        #SEDIMENT_SPECTRAL_SLOPE \n')
    f.write("%f" % sediment_concentration + '        #SEDIMENT_CONCENTRATION \n')
    f.write("%f" % adg440 + '        #adg440 (1/m), range: 0.0:2.5 \n')
    f.write("%f" % bbp660_BackscatterCoeff + '        #bbp660 (1/m), range 0:0.1\n')
    f.write("%f" % Bp660_BackscatterFraction + '      #Bp660_BackscatterFraction, range 0"0.05 \n')
    f.write("%f" % Sdg + '        #Sdg exponential spectral slope of dg absorption (1/nm) range: 0.01:0.02 \n')
    f.write("%f" % Sbp + '        #Sbp power spectral slope of backscattering coefficient (1/nm) range: 0:0.5\n')
    f.write("%f" % S_Bp + '       #S_Bp power spectral slope of backscattering fraction (1/nm) range: -0.2:0.2 \n')
    f.write("%d" % ncolinput + '        #NCOLINPUT \n')
    f.write("%d" % nquadainput + '        #NQUADAINPUT \n')
    f.write("%d" % nquadoinput + '        #NQUADOINPUT \n')
    f.write("%d" % MAXMORDINPUT + '        #MAXMORDINPUT \n')
    f.write("%d" % NTHETAV + '        #NTHETAV \n')
    f.write("%d" % NPHIV + '        #NPHIV \n')
    f.write("%d" % chla_homogeneity + '        #CHLA_HOMOGENEITY, 1=.true. 0=.false. \n')
    f.write("%d" % ocean_raman_flag + '        #OCEAN_RAMAN_FLAG, 1=.true. 0=.false. \n')
    f.write("%d" % ocean_fchla_flag + '        #OCEAN_FCHLA_FLAG, 1=.true. 0=.false. \n')
    f.write("%d" % ocean_fcdom_flag + '        #OCEAN_FCDOM_FLAG, 1=.true. 0=.false. \n')
    f.write("%d" % ap_select + '              #AP_SELECT, 1 Bricaud LUT, 2 Mixure of pico and micron cells in Ciott et al. 2002 \n')
    f.write("%d" % monochromatic_flag + '     #monochromatic_flag 1=.true. 0=.false. \n')
    f.write("%d" % hyspectral_flag + '        #HYSPECTRAL_FLAG, 1=.true. 0=.false. \n')
    f.write("%d" % npq_flag + '        #NPQ_FLAG, 1=.true. 0=.false. \n')
    f.write("%d" % ocean_phmx_one + '        #OCEAN_PHMX_ONE, 1=.true. 0=.false. \n')
    f.write("%d" % atmos_zero + '        #atmos_zero, 1=.true. 0=.false. \n')
    f.write("%d" % SUNGLINT_INPUT     + '        #SUNGLINT_INPUT, 0 include sun glint 1 no sun glint \n')
    f.write("%d" % gas_abs_flag + '        #GAS_ABS_FLAG, 1=.true. 0=.false. \n')
    f.write("%f" % OZONE_COLUMN + '       #ozone column amount in Dobson Unit \n')
    f.write("%f" % H2O_COLUMN + '       #water vapor column amount in cm \n')
    f.write("%f" % NO2_COLUMN + '       #no2 column amount in Dobson Unit \n')
    f.write("%f" % pressure_surface + '       # surface pressure in mb \n')
    f.write("%d" % wv_seg_flag + '        #wv_seg_flag, 0: all; 1: seg1+3only; 2: seg2only; 3 seg1+2+3; 4: seg4only \n')
    f.write("%f" % AirSensor_Height + '       # AirSensor_Height unit km \n')
    f.write("%d" % pss_flag[ipss] + '       # pseudospherical flag, 0 turn off; 1: turn on \n')
    f.write("%s" % aux_dir +'    #aux_dir \n')
    f.write("%s" % gas_absorption_coeff_dir +'    #gas_absorption_coeff_dir \n')
    f.write("%s" % atmos_profile_filename +'\n')
    f.write("%s" % aerosol_phasematrix_file_hi +'\n')
    f.write("%s" % aerosol_phasematrix_file_low +'\n')
    f.write("%s" % 'output_ps_' + filestrbase+'\n')
    if wind_vector is not None:
        f.write(f'{wind_x:.16g} {wind_y:.16g}  # wind direction cosines\n')
    f.close()


RH=np.array([0.30,0.50,0.70,0.75,0.80,0.85,0.90,0.95])

irh=5
wndspd=0.5

# None keeps the isotropic Gaussian surface. Otherwise supply a unit vector.
# Example: (0.5, 0.8660254) blows toward azimuth 60 degrees, counterclockwise
# from viewing azimuth zero (the glint half-plane), viewed from above.
# Wind speed remains wndspd in m/s; these components are dimensionless.
wind_vector = None  # e.g. (0.5, 0.8660254)

# Wrapper-compatible NetCDF4/HDF5 ('h5', 'hdf5', or 'nc') or heritage text ('txt').
# NetCDF4/HDF5 uses the wrapper's xarray and netCDF4 dependencies.
input_format = 'nml'  # 'nml' writes readable NAMELIST; 'txt' retains positional text

# Stable IDs from your saved case list; increment case_id for different settings.
# Produces input_ps_ocean_000001.h5, output_ps_ocean_000001.h5, and manifest_ocean.csv.
# Batch naming/provenance applies to HDF5/NetCDF inputs; text keeps legacy names.
batch_id = 'ocean'
case_id = 1
output_dir = '.'
# Optional label for the simulator executable you will run (e.g. a Git revision).
simulator_version = 'unrecorded'

# Default False keeps FWC=2.95e-6*wndspd**3.52 and the current spectral foam albedo.
# Set True to prescribe whitecap_fraction through the HDF5 input, independent
# of wind_vector. Fractions are dimensionless: 0.01 = 1%, 0 = no foam, 1 = full
# coverage. The solver uses WHITECAP_REFLECTANCE(wavelength) for foam albedo.
# Positive prescribed coverage raises core wind speeds below 0.5 m/s to 0.5 m/s.
# A prescribed fraction requires HDF5; text input retains the wind formula.
use_user_whitecap_fraction = False
whitecap_fraction = 0.01


#theta0 is the solar zenith angle in degrees.
theta0=45.0

wv_pace_ref=550.0

tau_ref_hi=0.2
tau_ref_low=0.0

Height_Particle_hi=5.0
Height_Particle_low=0.0

Height_Variance_Particle_hi=2.0
Height_Variance_Particle_low=2.0

Aerosol_Model=([-99,-98, -97, -1,11,12,13,14,15,16,17,18,19,20])
#Aerosol_Model=([-1]) # flexible FMF and RH options for Ahmad's aerosol model.

iaerosol=8

#IAEROSOL=11-20 corresponds to fine mode fraction of
#RATIO_FINE_MODE_ZIA=(/0.0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 0.95/) ! from personal communication with Zia

#IAEROSOL=-1: Zia aerosol models with flexible FMF and relative humidity.
#IAEROSOL=-98: Water clouds
#IAEROSOL=-99: flexible aerosol models output from seperate package
#IAEROSOL=-97: two layer aerosols, high and lower layer specified by two aerosol files

#AeroFMF=random.random()
AeroFMF=0.3

#bottom_case_select=np.array([-203 -202, -201, -200, 0, 1, 2, 3])
#                              !==-203 Ross Li Land Reflectance
#                              !==-202 Snow Reflectance
#                              !==-201 mRPV land Reflectance
#                              !==-200 Land Lambertian Reflectance
#                              !==0 no ocean water body
#                              !==1 CASE 1 WATER IOPS
#                              !==2 CASE 2 WATER IOPS
#							  !==3 Bio-2 model in polarimeter fitting
# negative values mean land surface, please use another script
# 0: atmosphere bounded by ocean surface only
bottom_case_select=np.array([0,1,-203])
albedo_ground=0.3
water_depth_max=200.0

# the following parameters are used in bottom_case_select==2
# chla, phytoplankton_index_refraction,phytoplankton_spectral_slope,
#sediment_sample_num,sediment_spectral_slope,sediment_concentration
chla=np.array([0.03, 0.3, 3, 10, 30])
ichla=2

phytoplankton_index_refraction=1.02
phytoplankton_spectral_slope=3.0

# sediment_sample_num between 1-27, see
# Zhang et al. (2024), DOI:10.1029/2023JD040181.
# Dataset version 1.3: https://zenodo.org/records/14171144
sediment_sample_num=1
sediment_spectral_slope=4.0
sediment_concentration=0.0

# the following parameters are used in bottom_case_select ==3, the seven parameter model
# chla, adg440, bbp660_BackscatterCoeff,Bp660_BackscatterFraction,Sdg,Sbp,S_Bp
adg440=1.0                         #adg440 (1/m), range: 0.0:2.5
bbp660_BackscatterCoeff=0.05       #bbp660 (1/m), range 0:0.1
Bp660_BackscatterFraction=0.01     #Bp660_BackscatterFraction, range 0"0.05
Sdg=0.015                          #Sdg exponential spectral slope of dg absorption (1/nm) range: 0.01:0.02
Sbp=0.3                            #Sbp power spectral slope of backscattering coefficient (1/nm) range: 0:0.5
S_Bp=0.01                          #S_Bp power spectral slope of backscattering fraction (1/nm) range: -0.2:0.2

ncolinput=40
nquadainput=40
nquadoinput=60
MAXMORDINPUT=40


# For each simulation, a whole set of viewing zenith and viewing azimuth angles will be reported to the h5 file.
# The angular resolution is determined by NTHETAV and NPHIV.
# NTHETAV specifies the number of viewing zenith in the range of 0-180,
# ThetaV=0 means light ray going up (sensor looking down), and ThetaV=180 means light ray going down (sensor looking up).
# NPHIV specifies the number of viewing azimuth angles between 0-180.
# PHIV=0 is the principal plane, which contains the sun glint; PHIV=180 is the backscattering half plane.

NTHETAV=36
NPHIV=19

chla_homogeneity=1
ocean_raman_flag=1
ocean_fchla_flag=0
ocean_fcdom_flag=0

ap_select = 1
monochromatic_flag=0
hyspectral_flag=0
npq_flag=0

ocean_phmx_one=1
# if true, only use one phase matrix for ocean waters
atmos_zero=0
SUNGLINT_INPUT=0

gas_abs_flag=1

# wv_seg_flag, 0: all; 1: seg1+3only; 2: seg2only; 3 seg1+2+3; 4: seg4only
# seg1: OCI wavelengths < 895 nm
# seg2: OCI Shortwave (SW) infrared (IR) bands include: 940, 1038, 1250, 1378, 1615, 2130, and 2260 nm.
# seg3: SPEXone wavelengths
# seg4: HARP2

wv_seg_flag=0
AirSensor_Height=2.2
pss_flag=np.array([0, 1])

# these two values are the reference values caculated from US standard atmosphere 1976.
OZONE_COLUMN=345.66 # OZONE IN THE WHOLE COLUMN IN DOBSON UNIT
H2O_COLUMN=1.4387   # WATER VAPOR IN THE WHOLE COLUMN IN CENTIMETERS.
NO2_COLUMN=0.2075   # NO2 IN THE WHOLE COLUMN IN DOBSON UNIT

pressure_surface=1013.0 #surface pressure in mb

aux_dir='/Users/pwzhai/Research/RT/SOS/SOS_Callable/Data/'
gas_absorption_coeff_dir='/Users/pwzhai/Research/RT/Gas_Absorption_Coefficients/'

atmos_profile_base='afglus'
atmos_profile_filename=atmos_profile_base+'.dat'
aerosol_phasematrix_file_hi='output_flexible_aerosol_fullwave.h5'
aerosol_phasematrix_file_low='output_flexible_aerosol_fullwave.h5'

#possible atmosphere profiles are:
#afglus.dat
#afglsw.dat
#afglss.dat
#afglmw.dat

###########
ipss=1
iocean=1

if(bottom_case_select[iocean]<0) :
	print("this script is for ocean only. Use another script for land surfaces!")
	sys.exit(1)

filestrbase='OceanCase%d' % bottom_case_select[iocean] \
	+ 'tau_ref_hi_%05.2f' % tau_ref_hi  \
	+ 'scatteror_hi_%05.2f' % Height_Particle_hi  \
	+ 'tau_ref_low_%05.2f' % tau_ref_low  \
	+ 'scatteror_low_%05.2f' % Height_Particle_low  \
	+'chla%05.2f' % chla[ichla] \
	+'theta0_%05.2f' %theta0
if __name__ == '__main__':
    ocean_input_writer(filestrbase,ipss,iocean, batch_id=batch_id, case_id=case_id,
                       output_dir=output_dir, simulator_version=simulator_version)
