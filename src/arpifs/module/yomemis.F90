 MODULE YOMEMIS

 USE PARKIND1 , ONLY : JPIM, JPRB
 USE PARCMA   , ONLY : JPMXTOCH
 USE RTTOV_CONST  , ONLY : NINST

 IMPLICIT NONE
 
 SAVE

!! Variables defining the mode to be used for the land
!! surface emissivity calculations. 
!! LATLAS ==> Use emissivity atlas
!! LDYN   ==> Dynamically retrieve emissivities 
!! LSKIN  ==> Use emissivity atlas and dynamically calculate Ts
!! By default, all modes are false

!! F. Karbou 2006
!! N. Bormann, bugfix 2007
!! W. Bell, Add windsat, Feb 2009
!! Q. Lu, add Fy3a mwts, mwhs, mwri, Mar 2009
!! N. Bormann, add ATMS, Mar 2011
!! LF. Meunier add high angle parametrization for AMSU/MHS, Aug 2012
!! LF. Meunier add ATMS over ice, Aug 2012
!! LF. Meunier add LCHECK_DYNEMIS and update MF atlases
!! E. Di Tomaso, N. Bormann, emis. channel over seaice, thresholds for land/sea/seaice discrimination, Feb 2013
!! LF. Meunier P. Chambon add SAPHIR, Nov 2013
!! C. Lupu        Updates to sensors and platform lists from rttov_consts, Nov 2014
!! P. Chambon, add GMI, Sept 2015
!! F. Suzat, add MWHS2, Fev 2016
!! V.Guidard,add LUSE_DYN_TSKIN and atlas for IASI

 LOGICAL :: LATLAS_AMSU
 LOGICAL :: LATLAS_PARAM_AMSU
 LOGICAL :: LDYN_AMSU
 LOGICAL :: LSKIN_AMSU
 LOGICAL :: LATLAS_SSMI
 LOGICAL :: LDYN_SSMI
 LOGICAL :: LSKIN_SSMI
 LOGICAL :: LATLAS_SSMIS
 LOGICAL :: LDYN_SSMIS
 LOGICAL :: LSKIN_SSMIS
 LOGICAL :: LATLAS_TMI
 LOGICAL :: LDYN_TMI
 LOGICAL :: LSKIN_TMI
 LOGICAL :: LATLAS_AMSRE
 LOGICAL :: LDYN_AMSRE
 LOGICAL :: LSKIN_AMSRE
 LOGICAL :: LATLAS_MWTS
 LOGICAL :: LDYN_MWTS
 LOGICAL :: LSKIN_MWTS
 LOGICAL :: LICE_MWTS
 LOGICAL :: LATLAS_MWHS
 LOGICAL :: LDYN_MWHS
 LOGICAL :: LSKIN_MWHS
 LOGICAL :: LICE_MWHS
 LOGICAL :: LATLAS_MWTS2
 LOGICAL :: LDYN_MWTS2
 LOGICAL :: LSKIN_MWTS2
 LOGICAL :: LICE_MWTS2
 LOGICAL :: LATLAS_MWHS2
 LOGICAL :: LDYN_MWHS2
 LOGICAL :: LSKIN_MWHS2
 LOGICAL :: LICE_MWHS2
 LOGICAL :: LATLAS_MTVZAGY
 LOGICAL :: LDYN_MTVZAGY
 LOGICAL :: LSKIN_MTVZAGY
 LOGICAL :: LICE_MTVZAGY
 LOGICAL :: LATLAS_AMSR2
 LOGICAL :: LDYN_AMSR2
 LOGICAL :: LSKIN_AMSR2
 LOGICAL :: LICE_AMSR2
 LOGICAL :: LATLAS_MWRI
 LOGICAL :: LDYN_MWRI
 LOGICAL :: LSKIN_MWRI
 LOGICAL :: LATLAS_WINDSAT
 LOGICAL :: LDYN_WINDSAT
 LOGICAL :: LSKIN_WINDSAT
 LOGICAL :: LATLAS_ATMS
 LOGICAL :: LDYN_ATMS
 LOGICAL :: LSKIN_ATMS
 LOGICAL :: LATLAS_SAPHIR
 LOGICAL :: LDYN_SAPHIR
 LOGICAL :: LSKIN_SAPHIR
 LOGICAL :: LATLAS_GMI
 LOGICAL :: LDYN_GMI
 LOGICAL :: LSKIN_GMI
 LOGICAL :: LICE_AMSU
 LOGICAL :: LICE_SSMI
 LOGICAL :: LICE_SSMIS
 LOGICAL :: LICE_TMI
 LOGICAL :: LICE_AMSRE
 LOGICAL :: LICE_WINDSAT
 LOGICAL :: LICE_ATMS
 LOGICAL :: LICE_SAPHIR
 LOGICAL :: LICE_GMI
 LOGICAL :: LDYN_EMIS(0:NINST-1)
 LOGICAL :: LDYN_TSKIN(0:NINST-1)
 LOGICAL :: LUSE_DYN_TSKIN(0:NINST-1)
 LOGICAL :: LATLAS_EMIS(0:NINST-1)
 LOGICAL :: LDYN_ICE(0:NINST-1)
 LOGICAL :: LCHECK_DYNEMIS
 LOGICAL :: LUSE_TELSEM
 LOGICAL :: LUSE_UWIRATLAS
! Now for IR
 LOGICAL :: LATLAS_SEV
 LOGICAL :: LSKIN_SEV
 LOGICAL :: LDYN_SEV

 INTEGER(KIND=JPIM) :: MEMIS_CHAN(0:NINST-1,JPMXTOCH)
! Channel used for emissivity retrieval over seaice
 INTEGER(KIND=JPIM) :: MEMIS_CHAN_ICE(0:NINST-1,JPMXTOCH)
! Channel used for skin temperature retrieval 
 INTEGER(KIND=JPIM) :: MTSKIN_CHAN(0:NINST-1)

! Threshold used for land/sea discrimination
 REAL(KIND=JPRB), PARAMETER  :: RLSTH=0.5_JPRB


! Emissivity atlases grid description (regular lat_lon grid)
TYPE ATLAS_GRIDDEF
  INTEGER(KIND=JPIM)  :: N_COLS ! Number of cols
  INTEGER(KIND=JPIM)  :: N_ROWS ! Number of rows
  INTEGER(KIND=JPIM)  :: N_LAT  ! Number of latitude in the grid
  INTEGER(KIND=JPIM)  :: N_LON  ! Number of longitude in the grid
  REAL(KIND=JPRB)     :: D_LAT  ! Grid resolution for latitude
  REAL(KIND=JPRB)     :: D_LON  ! Grid resolution for longitude
  REAL(KIND=JPRB)     :: F_LAT  ! First latitude point of the grid
  REAL(KIND=JPRB)     :: F_LON  ! First longitude point of the grid
  REAL(KIND=JPRB)     :: F_LAT_0! First latitude point of the grid as read in
                                ! the file
  REAL(KIND=JPRB)     :: F_LON_0! First longitude point of the grid as read in
                                ! the file
  INTEGER(KIND=JPIM),POINTER  :: INDEX(:,:) ! lat:lon
  REAL(KIND=JPRB),POINTER     :: ATLAS(:,:)
END TYPE ATLAS_GRIDDEF
! Threshold used for land/sea discrimination in the assignment of dy emissivity
 REAL(KIND=JPRB), PARAMETER  :: RLSTH_EMIS=0.01_JPRB

! Threshold used for land/sea discrimination in the assignment of atlas emissivity
 REAL(KIND=JPRB), PARAMETER  :: RLSTH_ATLAS=0.8_JPRB

! Threshold used for seaice/sea discrimination
  REAL(KIND=JPRB), PARAMETER  :: RISTH=0.01_JPRB

! Freezing point of sea water (with polar region salinity)
  REAL(KIND=JPRB), PARAMETER  :: RTSTH_ICE=271.45_JPRB
 
! Emissivity from an atlas
! - low angles (an1) and high angles (an2)
! the parameters should be updated in case the emissivity atlases change

 TYPE(ATLAS_GRIDDEF),TARGET     :: GRID_EMIS_AN1

 TYPE(ATLAS_GRIDDEF),TARGET     :: GRID_EMIS_AN2

 TYPE(ATLAS_GRIDDEF)            :: GRID_ATLAS_SSMIS

 TYPE(ATLAS_GRIDDEF)            :: GRID_ATLAS_SSMI

 TYPE(ATLAS_GRIDDEF)            :: GRID_ATLAS_SEVIRI

 TYPE(ATLAS_GRIDDEF)            :: GRID_ATLAS_IASI

! Table of coefficients for the parameterisation 

 TYPE(ATLAS_GRIDDEF)            :: GRID_DATA_MODEL
 INTEGER(KIND=JPIM) , PARAMETER :: CONST_PAR = 15
! The constant is needed in the emissivity parameterisation
! REAL(KIND=JPRB) ,DIMENSION(6)   ::  MW_COEF23, MW_COEF50, MW_COEF89

END MODULE YOMEMIS
