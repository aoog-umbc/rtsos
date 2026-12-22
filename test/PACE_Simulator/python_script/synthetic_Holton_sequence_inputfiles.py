import numpy as np
import random
import sys
from pace_input_io import input_filename, write_pace_input

def input_writer(filestrbase,chla,iaerosol,irh,theta0,tau_ref_hi):
    # Distinguish directional runs while preserving legacy names when omitted.
    if wind_vector is not None:
        wind_x, wind_y = wind_vector
        filestrbase += f'_wind_{wind_x:.8g}_{wind_y:.8g}'
    fileinput, filestrbase = input_filename(filestrbase, input_format, use_user_whitecap_fraction, whitecap_fraction)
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
            'chla': chla,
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
            'pss_flag': pss_flag,
            'Aux_Dir': aux_dir,
            'Atmos_Dir': gas_absorption_coeff_dir,
            'CFILE_AP': atmos_profile_filename,
            'Aerosol_Phasematrix_File_Hi': aerosol_phasematrix_file_hi,
            'Aerosol_Phasematrix_File_Low': aerosol_phasematrix_file_low,
            'OUTFILE': 'output_ps_' + filestrbase,
        }
        write_pace_input(fileinput, parameters, wind_vector=wind_vector,
                         use_user_whitecap_fraction=use_user_whitecap_fraction,
                         whitecap_fraction=whitecap_fraction)
        return fileinput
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
    f.write("%f" % chla             + '        #CHLa \n')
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
    f.write("%d" % pss_flag + '       # pseudospherical flag, 0 turn off; 1: turn on \n')
    f.write("%s" % aux_dir +'    #aux_dir \n')
    f.write("%s" % gas_absorption_coeff_dir +'    #gas_absorption_coeff_dir \n')
    f.write("%s" % atmos_profile_filename +'\n')
    f.write("%s" % aerosol_phasematrix_file_hi +'\n')
    f.write("%s" % aerosol_phasematrix_file_low +'\n')
    f.write("%s" % 'output_ps_' + filestrbase+'\n')
    if wind_vector is not None:
        f.write(f'{wind_x:.16g} {wind_y:.16g}  # wind direction cosines\n')
    f.close()


#tau_ref_hi=0.05
tau_ref_low=0.0

Height_Particle_hi=12.0
Height_Particle_low=4.0

Height_Variance_Particle_hi=2.0
Height_Variance_Particle_low=2.0


atmos_zero=0
gas_abs_flag=1
wv_seg_flag=0
SUNGLINT_INPUT=0


RH=np.array([0.30,0.50,0.70,0.75,0.80,0.85,0.90,0.95])
Aerosol_Model=([-99,-98, -97, -1,11,12,13,14,15,16,17,18,19,20])
AeroFMF=random.random()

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
iocean=1
wndspd=5.0

# None keeps the isotropic Gaussian surface. Otherwise supply a unit vector.
# Example: (0.5, 0.8660254) blows toward azimuth 60 degrees, counterclockwise
# from viewing azimuth zero (the glint half-plane), viewed from above.
# Wind speed remains wndspd in m/s; these components are dimensionless.
wind_vector = None  # e.g. (0.5, 0.8660254)

# Wrapper-compatible NetCDF4/HDF5 ('h5', 'hdf5', or 'nc') or heritage text ('txt').
# NetCDF4/HDF5 uses the wrapper's xarray and netCDF4 dependencies.
input_format = 'h5'  # 'nml' writes readable NAMELIST; 'txt' retains positional text

# Default False keeps FWC=2.95e-6*wndspd**3.52 and the current spectral foam albedo.
# Set True to prescribe whitecap_fraction through the HDF5 input, independent
# of wind_vector. Fractions are dimensionless: 0.01 = 1%, 0 = no foam, 1 = full
# coverage. The solver uses WHITECAP_REFLECTANCE(wavelength) for foam albedo.
# Positive prescribed coverage raises core wind speeds below 0.5 m/s to 0.5 m/s.
# A prescribed fraction requires HDF5; text input retains the wind formula.
use_user_whitecap_fraction = False
whitecap_fraction = 0.01

albedo_ground=0.3
water_depth_max=200.0


# the following parameters are used in bottom_case_select==2
# chla, phytoplankton_index_refraction,phytoplankton_spectral_slope,
#sediment_sample_num,sediment_spectral_slope,sediment_concentration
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
MAXMORDINPUT=20
NTHETAV=36
NPHIV=19

chla_homogeneity=1
ocean_raman_flag=1
ocean_fchla_flag=1
ocean_fcdom_flag=1

ap_select = 1
monochromatic_flag=0
hyspectral_flag=0
npq_flag=0

ocean_phmx_one=1
# if true, only use one phase matrix for ocean waters




AirSensor_Height=2.2
pss_flag=1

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
# Now lets generate the 10 terms of halton sequence between 0 and 1
dim=5
n_sample=10

def primes_from_2_to(n):
    sieve = np.ones(n // 3 + (n % 6 == 2), dtype=bool)
    for i in range(1, int(n ** 0.5) // 3 + 1):
        if sieve[i]:
            k = 3 * i + 1 | 1
            sieve[k * k // 3::2 * k] = False
            sieve[k * (k - 2 * (i & 1) + 4) // 3::2 * k] = False
    return np.r_[2, 3, ((3 * np.nonzero(sieve)[0][1:] + 1) | 1)]


def van_der_corput(n_sample, base=2):
    n_sample,base=int(n_sample),int(base)
    sequence = []
    for i in range(n_sample):
        n_th_number, denom = 0., 1.
        while i > 0:
            i, remainder = divmod(i, base)
            denom *= base
            n_th_number += remainder / denom
        sequence.append(n_th_number)

    return sequence


def halton(dim, n_sample):
    big_number = 10
    while 'Not enought primes':
        base = primes_from_2_to(big_number)[:dim]
        if len(base) == dim:
            break
        big_number += 1000

    # Generate a sample using a Van der Corput sequence per dimension.
    sample = [van_der_corput(n_sample + 1, dim) for dim in base]
    sample = np.stack(sample, axis=-1)[1:]

    return sample

hs=halton(dim,n_sample) #this gives the sequence of halton terms stacked in 
                       #n_sample dimensional array with 5 independent halton
                       # terms along each dimension
wv_pace_ref=873.0

# Now lets generate different input parameters and hence files based on halton sequnces

for j in range(n_sample):
    r=hs[j] #gives 1d array of 5 independent halton terms
    chla=0.01+r[0]*(10-0.01)# chla range=[0.01,10]
    theta0=0+r[1]*(85-0)#theta0 range=[0,85]
    tau_ref_hi=0+r[2]*(0.4-0)#tau_ref range=[0,0.4]
    irh=np.int64(r[3]*(8-1))#irh range=[0,7]
    iaerosol=np.int64(5+r[4]*(14-5))#iaerosol range=[11,20]
    filestrbase='chla%05.2f' % chla \
               +'iaerosol%d' % iaerosol \
               +'rh%05.2f' % RH[irh] \
               +'theta0%05.2f' %theta0 \
               +'tau_ref_hi%05.2f' %tau_ref_hi
    input_writer(filestrbase,chla,iaerosol,irh,theta0,tau_ref_hi)
#
#




