! ===============================================================
!  RTSOS – Radiative Transfer model based on Successive Orders of Scattering
!  Copyright (C) 2025  Pengwang Zhai
!
!  Licensed under the Creative Commons Attribution–NonCommercial 4.0
!  International License (CC BY-NC 4.0).
!  You may use, modify, and share this code for research and
!  educational purposes with proper attribution.
!  Commercial use requires written permission from the author.
!
!  Full license: https://creativecommons.org/licenses/by-nc/4.0/
!  Contact: Pengwang Zhai  |  [pwzhai@gmail.com]
! ===============================================================


! Native single-scene PACE NAMELIST input. Public names match the HDF5 schema.
! Defaults define one scalar scene; the Python wrapper can still supply sweeps.
MODULE PACE_NAMELIST_INPUT
USE, INTRINSIC :: IEEE_ARITHMETIC
IMPLICIT NONE
PRIVATE
PUBLIC :: PACE_NAMELIST_CONFIG, READ_PACE_NAMELIST_FILE

TYPE :: PACE_NAMELIST_CONFIG
  CHARACTER(LEN=360) :: Batch_ID=''
  CHARACTER(LEN=360) :: Case_ID=''
  CHARACTER(LEN=360) :: Config_SHA256=''
  CHARACTER(LEN=360) :: Simulator_Version=''
  INTEGER :: Input_Format_Version=3
  DOUBLE PRECISION :: Wind_Speed=5D0
  DOUBLE PRECISION :: Solar_Zenith_Angle=20D0
  DOUBLE PRECISION :: wv_pace_ref=532D0
  DOUBLE PRECISION :: tau_ref_hi=0.1D0
  DOUBLE PRECISION :: height_particle_hi=15D0
  DOUBLE PRECISION :: height_particle_variance_hi=2D0
  DOUBLE PRECISION :: tau_ref_low=0D0
  DOUBLE PRECISION :: height_particle_low=-1D0
  DOUBLE PRECISION :: height_particle_variance_low=-1D0
  INTEGER :: Aerosol_Model=-1
  DOUBLE PRECISION :: Aerosol_FMF=0.3D0
  DOUBLE PRECISION :: Relative_Humidity=0.3D0
  INTEGER :: OCEAN_CASE_SELECT=1
  DOUBLE PRECISION :: albedo_ground=0.3D0
  DOUBLE PRECISION :: water_depth_max=200D0
  DOUBLE PRECISION :: chla=0.03D0
  DOUBLE PRECISION :: phytoplankton_index_refraction=1.02D0
  DOUBLE PRECISION :: phytoplankton_spectral_slope=3D0
  INTEGER :: sediment_sample_num=1
  DOUBLE PRECISION :: sediment_spectral_slope=4D0
  DOUBLE PRECISION :: sediment_concentration=0D0
  DOUBLE PRECISION :: adg440=1D0
  DOUBLE PRECISION :: bbp660_BackscatterCoeff=0.05D0
  DOUBLE PRECISION :: Bp660_BackscatterFraction=0.01D0
  DOUBLE PRECISION :: Sdg=0.015D0
  DOUBLE PRECISION :: Sbp=0.3D0
  DOUBLE PRECISION :: S_Bp=0.01D0
  INTEGER :: ncolinput=40
  INTEGER :: nquadainput=40
  INTEGER :: nquadoinput=60
  INTEGER :: MAXMORDINPUT=40
  INTEGER :: NTHETAV=36
  INTEGER :: NPHIV=19
  INTEGER :: CHLA_HOMOGENEITY=1
  INTEGER :: OCEAN_RAMAN_FLAG=1
  INTEGER :: OCEAN_FCHLA_FLAG=1
  INTEGER :: OCEAN_FCDOM_FLAG=1
  INTEGER :: ap_select=1
  INTEGER :: MONOCHROMATIC_FLAG=0
  INTEGER :: hyspectral_flag=0
  INTEGER :: NonPhotochemicalQuenching_FLAG=0
  INTEGER :: OCEAN_PHMX_ONE=1
  INTEGER :: ATMOS_ZERO=0
  INTEGER :: SUN_GLINT_FLAG=0
  INTEGER :: gas_abs_flag=1
  DOUBLE PRECISION :: OZONE_COLUMN_DobsonUnit=345.66D0
  DOUBLE PRECISION :: H2O_COLUMN=1.4387D0
  DOUBLE PRECISION :: NO2_COLUMN_DobsonUnit=0.2075D0
  DOUBLE PRECISION :: Pressure_Surface_mb=1013D0
  INTEGER :: WAVEBAND_SEG_FLAG=0
  DOUBLE PRECISION :: AirSensor_Height=2.2D0
  INTEGER :: pss_flag=0
  CHARACTER(LEN=360) :: Aux_Dir='./Data/'
  CHARACTER(LEN=360) :: Atmos_Dir='./Gas_Absorption_Coefficients/'
  CHARACTER(LEN=360) :: CFILE_AP='afglus.dat'
  CHARACTER(LEN=360) :: Aerosol_Phasematrix_File_Hi=''
  CHARACTER(LEN=360) :: Aerosol_Phasematrix_File_Low=''
  CHARACTER(LEN=360) :: OUTFILE=''
  INTEGER :: Use_User_Whitecap_Fraction=0
  DOUBLE PRECISION :: Whitecap_Fraction=0.01D0
  DOUBLE PRECISION :: Wind_X=0.0D0
  DOUBLE PRECISION :: Wind_Y=0.0D0
  DOUBLE PRECISION :: Wind_Direction=0.0D0
  CHARACTER(LEN=360) :: land_ref_spectra_filename=''
  CHARACTER(LEN=360) :: Input_File=''
  CHARACTER(LEN=360) :: Case_Description=''
END TYPE PACE_NAMELIST_CONFIG

CONTAINS

SUBROUTINE READ_PACE_NAMELIST_FILE(filename,config)
CHARACTER(LEN=*),INTENT(IN) :: filename
TYPE(PACE_NAMELIST_CONFIG),INTENT(OUT) :: config
INTEGER :: unit,err
CHARACTER(LEN=1024) :: message
CHARACTER(LEN=4096) :: Batch_ID
CHARACTER(LEN=4096) :: Case_ID
CHARACTER(LEN=4096) :: Config_SHA256
CHARACTER(LEN=4096) :: Simulator_Version
INTEGER :: Input_Format_Version
DOUBLE PRECISION :: Wind_Speed
DOUBLE PRECISION :: Solar_Zenith_Angle
DOUBLE PRECISION :: wv_pace_ref
DOUBLE PRECISION :: tau_ref_hi
DOUBLE PRECISION :: height_particle_hi
DOUBLE PRECISION :: height_particle_variance_hi
DOUBLE PRECISION :: tau_ref_low
DOUBLE PRECISION :: height_particle_low
DOUBLE PRECISION :: height_particle_variance_low
INTEGER :: Aerosol_Model
DOUBLE PRECISION :: Aerosol_FMF
DOUBLE PRECISION :: Relative_Humidity
INTEGER :: OCEAN_CASE_SELECT
DOUBLE PRECISION :: albedo_ground
DOUBLE PRECISION :: water_depth_max
DOUBLE PRECISION :: chla
DOUBLE PRECISION :: phytoplankton_index_refraction
DOUBLE PRECISION :: phytoplankton_spectral_slope
INTEGER :: sediment_sample_num
DOUBLE PRECISION :: sediment_spectral_slope
DOUBLE PRECISION :: sediment_concentration
DOUBLE PRECISION :: adg440
DOUBLE PRECISION :: bbp660_BackscatterCoeff
DOUBLE PRECISION :: Bp660_BackscatterFraction
DOUBLE PRECISION :: Sdg
DOUBLE PRECISION :: Sbp
DOUBLE PRECISION :: S_Bp
INTEGER :: ncolinput
INTEGER :: nquadainput
INTEGER :: nquadoinput
INTEGER :: MAXMORDINPUT
INTEGER :: NTHETAV
INTEGER :: NPHIV
INTEGER :: CHLA_HOMOGENEITY
INTEGER :: OCEAN_RAMAN_FLAG
INTEGER :: OCEAN_FCHLA_FLAG
INTEGER :: OCEAN_FCDOM_FLAG
INTEGER :: ap_select
INTEGER :: MONOCHROMATIC_FLAG
INTEGER :: hyspectral_flag
INTEGER :: NonPhotochemicalQuenching_FLAG
INTEGER :: OCEAN_PHMX_ONE
INTEGER :: ATMOS_ZERO
INTEGER :: SUN_GLINT_FLAG
INTEGER :: gas_abs_flag
DOUBLE PRECISION :: OZONE_COLUMN_DobsonUnit
DOUBLE PRECISION :: H2O_COLUMN
DOUBLE PRECISION :: NO2_COLUMN_DobsonUnit
DOUBLE PRECISION :: Pressure_Surface_mb
INTEGER :: WAVEBAND_SEG_FLAG
DOUBLE PRECISION :: AirSensor_Height
INTEGER :: pss_flag
CHARACTER(LEN=4096) :: Aux_Dir
CHARACTER(LEN=4096) :: Atmos_Dir
CHARACTER(LEN=4096) :: CFILE_AP
CHARACTER(LEN=4096) :: Aerosol_Phasematrix_File_Hi
CHARACTER(LEN=4096) :: Aerosol_Phasematrix_File_Low
CHARACTER(LEN=4096) :: OUTFILE
INTEGER :: Use_User_Whitecap_Fraction
DOUBLE PRECISION :: Whitecap_Fraction
DOUBLE PRECISION :: Wind_X
DOUBLE PRECISION :: Wind_Y
DOUBLE PRECISION :: Wind_Direction
CHARACTER(LEN=4096) :: land_ref_spectra_filename
CHARACTER(LEN=4096) :: Input_File
CHARACTER(LEN=4096) :: Case_Description
NAMELIST /RTSOS_INPUT/ &
  Batch_ID, &
  Case_ID, &
  Config_SHA256, &
  Simulator_Version, &
  Input_Format_Version, &
  Wind_Speed, &
  Solar_Zenith_Angle, &
  wv_pace_ref, &
  tau_ref_hi, &
  height_particle_hi, &
  height_particle_variance_hi, &
  tau_ref_low, &
  height_particle_low, &
  height_particle_variance_low, &
  Aerosol_Model, &
  Aerosol_FMF, &
  Relative_Humidity, &
  OCEAN_CASE_SELECT, &
  albedo_ground, &
  water_depth_max, &
  chla, &
  phytoplankton_index_refraction, &
  phytoplankton_spectral_slope, &
  sediment_sample_num, &
  sediment_spectral_slope, &
  sediment_concentration, &
  adg440, &
  bbp660_BackscatterCoeff, &
  Bp660_BackscatterFraction, &
  Sdg, &
  Sbp, &
  S_Bp, &
  ncolinput, &
  nquadainput, &
  nquadoinput, &
  MAXMORDINPUT, &
  NTHETAV, &
  NPHIV, &
  CHLA_HOMOGENEITY, &
  OCEAN_RAMAN_FLAG, &
  OCEAN_FCHLA_FLAG, &
  OCEAN_FCDOM_FLAG, &
  ap_select, &
  MONOCHROMATIC_FLAG, &
  hyspectral_flag, &
  NonPhotochemicalQuenching_FLAG, &
  OCEAN_PHMX_ONE, &
  ATMOS_ZERO, &
  SUN_GLINT_FLAG, &
  gas_abs_flag, &
  OZONE_COLUMN_DobsonUnit, &
  H2O_COLUMN, &
  NO2_COLUMN_DobsonUnit, &
  Pressure_Surface_mb, &
  WAVEBAND_SEG_FLAG, &
  AirSensor_Height, &
  pss_flag, &
  Aux_Dir, &
  Atmos_Dir, &
  CFILE_AP, &
  Aerosol_Phasematrix_File_Hi, &
  Aerosol_Phasematrix_File_Low, &
  OUTFILE, &
  Use_User_Whitecap_Fraction, &
  Whitecap_Fraction, &
  Wind_X, &
  Wind_Y, &
  Wind_Direction, &
  land_ref_spectra_filename, &
  Input_File, &
  Case_Description

config=PACE_NAMELIST_CONFIG()
Batch_ID=config%Batch_ID
Case_ID=config%Case_ID
Config_SHA256=config%Config_SHA256
Simulator_Version=config%Simulator_Version
Input_Format_Version=config%Input_Format_Version
Wind_Speed=config%Wind_Speed
Solar_Zenith_Angle=config%Solar_Zenith_Angle
wv_pace_ref=config%wv_pace_ref
tau_ref_hi=config%tau_ref_hi
height_particle_hi=config%height_particle_hi
height_particle_variance_hi=config%height_particle_variance_hi
tau_ref_low=config%tau_ref_low
height_particle_low=config%height_particle_low
height_particle_variance_low=config%height_particle_variance_low
Aerosol_Model=config%Aerosol_Model
Aerosol_FMF=config%Aerosol_FMF
Relative_Humidity=config%Relative_Humidity
OCEAN_CASE_SELECT=config%OCEAN_CASE_SELECT
albedo_ground=config%albedo_ground
water_depth_max=config%water_depth_max
chla=config%chla
phytoplankton_index_refraction=config%phytoplankton_index_refraction
phytoplankton_spectral_slope=config%phytoplankton_spectral_slope
sediment_sample_num=config%sediment_sample_num
sediment_spectral_slope=config%sediment_spectral_slope
sediment_concentration=config%sediment_concentration
adg440=config%adg440
bbp660_BackscatterCoeff=config%bbp660_BackscatterCoeff
Bp660_BackscatterFraction=config%Bp660_BackscatterFraction
Sdg=config%Sdg
Sbp=config%Sbp
S_Bp=config%S_Bp
ncolinput=config%ncolinput
nquadainput=config%nquadainput
nquadoinput=config%nquadoinput
MAXMORDINPUT=config%MAXMORDINPUT
NTHETAV=config%NTHETAV
NPHIV=config%NPHIV
CHLA_HOMOGENEITY=config%CHLA_HOMOGENEITY
OCEAN_RAMAN_FLAG=config%OCEAN_RAMAN_FLAG
OCEAN_FCHLA_FLAG=config%OCEAN_FCHLA_FLAG
OCEAN_FCDOM_FLAG=config%OCEAN_FCDOM_FLAG
ap_select=config%ap_select
MONOCHROMATIC_FLAG=config%MONOCHROMATIC_FLAG
hyspectral_flag=config%hyspectral_flag
NonPhotochemicalQuenching_FLAG=config%NonPhotochemicalQuenching_FLAG
OCEAN_PHMX_ONE=config%OCEAN_PHMX_ONE
ATMOS_ZERO=config%ATMOS_ZERO
SUN_GLINT_FLAG=config%SUN_GLINT_FLAG
gas_abs_flag=config%gas_abs_flag
OZONE_COLUMN_DobsonUnit=config%OZONE_COLUMN_DobsonUnit
H2O_COLUMN=config%H2O_COLUMN
NO2_COLUMN_DobsonUnit=config%NO2_COLUMN_DobsonUnit
Pressure_Surface_mb=config%Pressure_Surface_mb
WAVEBAND_SEG_FLAG=config%WAVEBAND_SEG_FLAG
AirSensor_Height=config%AirSensor_Height
pss_flag=config%pss_flag
Aux_Dir=config%Aux_Dir
Atmos_Dir=config%Atmos_Dir
CFILE_AP=config%CFILE_AP
Aerosol_Phasematrix_File_Hi=config%Aerosol_Phasematrix_File_Hi
Aerosol_Phasematrix_File_Low=config%Aerosol_Phasematrix_File_Low
OUTFILE=config%OUTFILE
Use_User_Whitecap_Fraction=config%Use_User_Whitecap_Fraction
Whitecap_Fraction=config%Whitecap_Fraction
Wind_X=IEEE_VALUE(0.0D0,IEEE_QUIET_NAN)
Wind_Y=IEEE_VALUE(0.0D0,IEEE_QUIET_NAN)
Wind_Direction=IEEE_VALUE(0.0D0,IEEE_QUIET_NAN)
land_ref_spectra_filename=config%land_ref_spectra_filename
Input_File=config%Input_File
Case_Description=config%Case_Description
OPEN(NEWUNIT=unit,FILE=filename,STATUS='OLD',ACTION='READ',IOSTAT=err,IOMSG=message)
IF(err/=0)CALL NAMELIST_ERROR('Cannot open '//TRIM(filename)//': '//TRIM(message))
READ(unit,NML=RTSOS_INPUT,IOSTAT=err,IOMSG=message)
CLOSE(unit)
IF(err/=0)CALL NAMELIST_ERROR('Cannot read &RTSOS_INPUT in '//TRIM(filename)//': '//TRIM(message))

IF(LEN_TRIM(Batch_ID)>LEN(config%Batch_ID)) &
    CALL NAMELIST_ERROR('Batch_ID exceeds the 360-byte input buffer')
IF(LEN_TRIM(Case_ID)>LEN(config%Case_ID)) &
    CALL NAMELIST_ERROR('Case_ID exceeds the 360-byte input buffer')
IF(LEN_TRIM(Config_SHA256)>LEN(config%Config_SHA256)) &
    CALL NAMELIST_ERROR('Config_SHA256 exceeds the 360-byte input buffer')
IF(LEN_TRIM(Simulator_Version)>LEN(config%Simulator_Version)) &
    CALL NAMELIST_ERROR('Simulator_Version exceeds the 360-byte input buffer')
IF(.NOT.IEEE_IS_FINITE(Wind_Speed))CALL NAMELIST_ERROR('Wind_Speed must be finite')
IF(.NOT.IEEE_IS_FINITE(Solar_Zenith_Angle))CALL NAMELIST_ERROR('Solar_Zenith_Angle must be finite')
IF(.NOT.IEEE_IS_FINITE(wv_pace_ref))CALL NAMELIST_ERROR('wv_pace_ref must be finite')
IF(.NOT.IEEE_IS_FINITE(tau_ref_hi))CALL NAMELIST_ERROR('tau_ref_hi must be finite')
IF(.NOT.IEEE_IS_FINITE(height_particle_hi))CALL NAMELIST_ERROR('height_particle_hi must be finite')
IF(.NOT.IEEE_IS_FINITE(height_particle_variance_hi))CALL NAMELIST_ERROR('height_particle_variance_hi must be finite')
IF(.NOT.IEEE_IS_FINITE(tau_ref_low))CALL NAMELIST_ERROR('tau_ref_low must be finite')
IF(.NOT.IEEE_IS_FINITE(height_particle_low))CALL NAMELIST_ERROR('height_particle_low must be finite')
IF(.NOT.IEEE_IS_FINITE(height_particle_variance_low))CALL NAMELIST_ERROR('height_particle_variance_low must be finite')
IF(.NOT.IEEE_IS_FINITE(Aerosol_FMF))CALL NAMELIST_ERROR('Aerosol_FMF must be finite')
IF(.NOT.IEEE_IS_FINITE(Relative_Humidity))CALL NAMELIST_ERROR('Relative_Humidity must be finite')
IF(.NOT.IEEE_IS_FINITE(albedo_ground))CALL NAMELIST_ERROR('albedo_ground must be finite')
IF(.NOT.IEEE_IS_FINITE(water_depth_max))CALL NAMELIST_ERROR('water_depth_max must be finite')
IF(.NOT.IEEE_IS_FINITE(chla))CALL NAMELIST_ERROR('chla must be finite')
IF(.NOT.IEEE_IS_FINITE(phytoplankton_index_refraction))CALL NAMELIST_ERROR('phytoplankton_index_refraction must be finite')
IF(.NOT.IEEE_IS_FINITE(phytoplankton_spectral_slope))CALL NAMELIST_ERROR('phytoplankton_spectral_slope must be finite')
IF(.NOT.IEEE_IS_FINITE(sediment_spectral_slope))CALL NAMELIST_ERROR('sediment_spectral_slope must be finite')
IF(.NOT.IEEE_IS_FINITE(sediment_concentration))CALL NAMELIST_ERROR('sediment_concentration must be finite')
IF(.NOT.IEEE_IS_FINITE(adg440))CALL NAMELIST_ERROR('adg440 must be finite')
IF(.NOT.IEEE_IS_FINITE(bbp660_BackscatterCoeff))CALL NAMELIST_ERROR('bbp660_BackscatterCoeff must be finite')
IF(.NOT.IEEE_IS_FINITE(Bp660_BackscatterFraction))CALL NAMELIST_ERROR('Bp660_BackscatterFraction must be finite')
IF(.NOT.IEEE_IS_FINITE(Sdg))CALL NAMELIST_ERROR('Sdg must be finite')
IF(.NOT.IEEE_IS_FINITE(Sbp))CALL NAMELIST_ERROR('Sbp must be finite')
IF(.NOT.IEEE_IS_FINITE(S_Bp))CALL NAMELIST_ERROR('S_Bp must be finite')
IF(CHLA_HOMOGENEITY/=0 .AND. CHLA_HOMOGENEITY/=1)CALL NAMELIST_ERROR('CHLA_HOMOGENEITY must be 0 or 1')
IF(OCEAN_RAMAN_FLAG/=0 .AND. OCEAN_RAMAN_FLAG/=1)CALL NAMELIST_ERROR('OCEAN_RAMAN_FLAG must be 0 or 1')
IF(OCEAN_FCHLA_FLAG/=0 .AND. OCEAN_FCHLA_FLAG/=1)CALL NAMELIST_ERROR('OCEAN_FCHLA_FLAG must be 0 or 1')
IF(OCEAN_FCDOM_FLAG/=0 .AND. OCEAN_FCDOM_FLAG/=1)CALL NAMELIST_ERROR('OCEAN_FCDOM_FLAG must be 0 or 1')
IF(MONOCHROMATIC_FLAG/=0 .AND. MONOCHROMATIC_FLAG/=1)CALL NAMELIST_ERROR('MONOCHROMATIC_FLAG must be 0 or 1')
IF(hyspectral_flag/=0 .AND. hyspectral_flag/=1)CALL NAMELIST_ERROR('hyspectral_flag must be 0 or 1')
IF(NonPhotochemicalQuenching_FLAG/=0 .AND. NonPhotochemicalQuenching_FLAG/=1) &
    CALL NAMELIST_ERROR('NonPhotochemicalQuenching_FLAG must be 0 or 1')
IF(OCEAN_PHMX_ONE/=0 .AND. OCEAN_PHMX_ONE/=1)CALL NAMELIST_ERROR('OCEAN_PHMX_ONE must be 0 or 1')
IF(ATMOS_ZERO/=0 .AND. ATMOS_ZERO/=1)CALL NAMELIST_ERROR('ATMOS_ZERO must be 0 or 1')
IF(SUN_GLINT_FLAG/=0 .AND. SUN_GLINT_FLAG/=1)CALL NAMELIST_ERROR('SUN_GLINT_FLAG must be 0 or 1')
IF(gas_abs_flag/=0 .AND. gas_abs_flag/=1)CALL NAMELIST_ERROR('gas_abs_flag must be 0 or 1')
IF(.NOT.IEEE_IS_FINITE(OZONE_COLUMN_DobsonUnit))CALL NAMELIST_ERROR('OZONE_COLUMN_DobsonUnit must be finite')
IF(.NOT.IEEE_IS_FINITE(H2O_COLUMN))CALL NAMELIST_ERROR('H2O_COLUMN must be finite')
IF(.NOT.IEEE_IS_FINITE(NO2_COLUMN_DobsonUnit))CALL NAMELIST_ERROR('NO2_COLUMN_DobsonUnit must be finite')
IF(.NOT.IEEE_IS_FINITE(Pressure_Surface_mb))CALL NAMELIST_ERROR('Pressure_Surface_mb must be finite')
IF(.NOT.IEEE_IS_FINITE(AirSensor_Height))CALL NAMELIST_ERROR('AirSensor_Height must be finite')
IF(pss_flag/=0 .AND. pss_flag/=1)CALL NAMELIST_ERROR('pss_flag must be 0 or 1')
IF(LEN_TRIM(Aux_Dir)>LEN(config%Aux_Dir)) &
    CALL NAMELIST_ERROR('Aux_Dir exceeds the 360-byte input buffer')
IF(LEN_TRIM(Atmos_Dir)>LEN(config%Atmos_Dir)) &
    CALL NAMELIST_ERROR('Atmos_Dir exceeds the 360-byte input buffer')
IF(LEN_TRIM(CFILE_AP)>LEN(config%CFILE_AP)) &
    CALL NAMELIST_ERROR('CFILE_AP exceeds the 360-byte input buffer')
IF(LEN_TRIM(Aerosol_Phasematrix_File_Hi)>LEN(config%Aerosol_Phasematrix_File_Hi)) &
    CALL NAMELIST_ERROR('Aerosol_Phasematrix_File_Hi exceeds the 360-byte input buffer')
IF(LEN_TRIM(Aerosol_Phasematrix_File_Low)>LEN(config%Aerosol_Phasematrix_File_Low)) &
    CALL NAMELIST_ERROR('Aerosol_Phasematrix_File_Low exceeds the 360-byte input buffer')
IF(LEN_TRIM(OUTFILE)>LEN(config%OUTFILE)) &
    CALL NAMELIST_ERROR('OUTFILE exceeds the 360-byte input buffer')
IF(Use_User_Whitecap_Fraction/=0 .AND. Use_User_Whitecap_Fraction/=1) &
    CALL NAMELIST_ERROR('Use_User_Whitecap_Fraction must be 0 or 1')
IF(.NOT.IEEE_IS_FINITE(Whitecap_Fraction))CALL NAMELIST_ERROR('Whitecap_Fraction must be finite')
IF(.NOT.IEEE_IS_FINITE(Wind_X) .AND. .NOT.IEEE_IS_NAN(Wind_X)) &
    CALL NAMELIST_ERROR('Wind_X must be finite or omitted')
IF(.NOT.IEEE_IS_FINITE(Wind_Y) .AND. .NOT.IEEE_IS_NAN(Wind_Y)) &
    CALL NAMELIST_ERROR('Wind_Y must be finite or omitted')
IF(.NOT.IEEE_IS_FINITE(Wind_Direction) .AND. .NOT.IEEE_IS_NAN(Wind_Direction)) &
    CALL NAMELIST_ERROR('Wind_Direction must be finite or omitted')
IF(LEN_TRIM(land_ref_spectra_filename)>LEN(config%land_ref_spectra_filename)) &
    CALL NAMELIST_ERROR('land_ref_spectra_filename exceeds the 360-byte input buffer')
IF(LEN_TRIM(Input_File)>LEN(config%Input_File)) &
    CALL NAMELIST_ERROR('Input_File exceeds the 360-byte input buffer')
IF(LEN_TRIM(Case_Description)>LEN(config%Case_Description)) &
    CALL NAMELIST_ERROR('Case_Description exceeds the 360-byte input buffer')
IF(Input_Format_Version<1 .OR. Input_Format_Version>3)CALL NAMELIST_ERROR('Unsupported Input_Format_Version')
config%Batch_ID=Batch_ID
config%Case_ID=Case_ID
config%Config_SHA256=Config_SHA256
config%Simulator_Version=Simulator_Version
config%Input_Format_Version=Input_Format_Version
config%Wind_Speed=Wind_Speed
config%Solar_Zenith_Angle=Solar_Zenith_Angle
config%wv_pace_ref=wv_pace_ref
config%tau_ref_hi=tau_ref_hi
config%height_particle_hi=height_particle_hi
config%height_particle_variance_hi=height_particle_variance_hi
config%tau_ref_low=tau_ref_low
config%height_particle_low=height_particle_low
config%height_particle_variance_low=height_particle_variance_low
config%Aerosol_Model=Aerosol_Model
config%Aerosol_FMF=Aerosol_FMF
config%Relative_Humidity=Relative_Humidity
config%OCEAN_CASE_SELECT=OCEAN_CASE_SELECT
config%albedo_ground=albedo_ground
config%water_depth_max=water_depth_max
config%chla=chla
config%phytoplankton_index_refraction=phytoplankton_index_refraction
config%phytoplankton_spectral_slope=phytoplankton_spectral_slope
config%sediment_sample_num=sediment_sample_num
config%sediment_spectral_slope=sediment_spectral_slope
config%sediment_concentration=sediment_concentration
config%adg440=adg440
config%bbp660_BackscatterCoeff=bbp660_BackscatterCoeff
config%Bp660_BackscatterFraction=Bp660_BackscatterFraction
config%Sdg=Sdg
config%Sbp=Sbp
config%S_Bp=S_Bp
config%ncolinput=ncolinput
config%nquadainput=nquadainput
config%nquadoinput=nquadoinput
config%MAXMORDINPUT=MAXMORDINPUT
config%NTHETAV=NTHETAV
config%NPHIV=NPHIV
config%CHLA_HOMOGENEITY=CHLA_HOMOGENEITY
config%OCEAN_RAMAN_FLAG=OCEAN_RAMAN_FLAG
config%OCEAN_FCHLA_FLAG=OCEAN_FCHLA_FLAG
config%OCEAN_FCDOM_FLAG=OCEAN_FCDOM_FLAG
config%ap_select=ap_select
config%MONOCHROMATIC_FLAG=MONOCHROMATIC_FLAG
config%hyspectral_flag=hyspectral_flag
config%NonPhotochemicalQuenching_FLAG=NonPhotochemicalQuenching_FLAG
config%OCEAN_PHMX_ONE=OCEAN_PHMX_ONE
config%ATMOS_ZERO=ATMOS_ZERO
config%SUN_GLINT_FLAG=SUN_GLINT_FLAG
config%gas_abs_flag=gas_abs_flag
config%OZONE_COLUMN_DobsonUnit=OZONE_COLUMN_DobsonUnit
config%H2O_COLUMN=H2O_COLUMN
config%NO2_COLUMN_DobsonUnit=NO2_COLUMN_DobsonUnit
config%Pressure_Surface_mb=Pressure_Surface_mb
config%WAVEBAND_SEG_FLAG=WAVEBAND_SEG_FLAG
config%AirSensor_Height=AirSensor_Height
config%pss_flag=pss_flag
config%Aux_Dir=Aux_Dir
config%Atmos_Dir=Atmos_Dir
config%CFILE_AP=CFILE_AP
config%Aerosol_Phasematrix_File_Hi=Aerosol_Phasematrix_File_Hi
config%Aerosol_Phasematrix_File_Low=Aerosol_Phasematrix_File_Low
config%OUTFILE=OUTFILE
config%Use_User_Whitecap_Fraction=Use_User_Whitecap_Fraction
config%Whitecap_Fraction=Whitecap_Fraction
config%Wind_X=Wind_X
config%Wind_Y=Wind_Y
config%Wind_Direction=Wind_Direction
config%land_ref_spectra_filename=land_ref_spectra_filename
config%Input_File=Input_File
config%Case_Description=Case_Description
END SUBROUTINE READ_PACE_NAMELIST_FILE

SUBROUTINE NAMELIST_ERROR(message)
CHARACTER(LEN=*),INTENT(IN) :: message
WRITE(*,'(A)')'PACE INPUT ERROR: '//TRIM(message)
ERROR STOP 1
END SUBROUTINE NAMELIST_ERROR
END MODULE PACE_NAMELIST_INPUT
