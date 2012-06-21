MODULE YOMTVRAD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!*

!     /YOMTVRAD/  J. PAILLEUX 90/11/30

! Rose Munro (Dec 1997) Add pointers for multiple satellite series, 
!                       id's and subtypes 
! Rose Munro (Jun 1998) Add QMAXRT, O3MAXRT and O3MINRT for new RT model

!     TABLES DEFINING ALL THE LOGISTICS FOR TOVS RADIANCE COMPUTATION.

!   COMMENTS:
!   --------

!     RADPRE  : PRESSURE LEVELS USED IN THE RAD. TRANSF. MODEL
!     VDZCOR  : SATEM THICKNESS CORRELATION MATRIX
!     OERRDZ  : SATEM THICKNESS OBSERVATION ERRORS
!     OERRPWCREL: SATEM PWC OBSERVATION ERROR, relative to SPWC
!     ORERPWC : SATEM PWC ROUND-OFF OBSERVATION ERROR
!     NJPPF   : number of tovs that the tovs-code is processing in one go
!     TMAXRT  : Validity bounds of RT-regression, MAX(T)
!     TMINRT  : Validity bounds of RT-regression, min(T)
!     QMAXRT  : Validity bounds of RT-regression, MAX(Q)
!     QMINRT  : Validity bounds of RT-regression, min(Q)
!     O3MAXRT : Validity bounds of RT-regression, MAX(O3)
!     O3MINRT : Validity bounds of RT-regression, min(O3)
!     O3CLRT  : OZONE climatology.
!     TOVSCVBG: TOVS control variable, background
!     TOVSCVER: TOVS control variable, standard deviation of error in bg
!     TOVSCVX : TOVS control variable, value
!     TOVSCVX5: TOVS control variable, trajectory
!     NVATOVINDX: Index to TOVS data in control variable
!     NVATOVOFF:  Offset to TOVS data in control variable
!     TVTSBGE_LAND : TOVS Ts background error, land
!     TVTSBGE_SEA  : TOVS Ts background error, sea
!     TVTSBGE_ICE  : TOVS Ts background error, ice
!     MEMIS_SW     : switch for new ice /land classif method for emis

!  VARIABLES AND PARAMETERS USED AS DIMENSIONS IN THESE ARRAYS ARE
!  RESPECTIVELY DEFINED IN COMDECKS "YOMDIMO" AND "PARDIMO".

!      REAL RADPRE (NLSAT)
!      INTEGER MNDZL  (NSATGRP)
!      INTEGER MDZLNH (NDZLAY,NSATGRP)
!      INTEGER MDZLNL (NDZLAY,NSATGRP)
!      REAL VDZCOR(NDZLAY,NDZLAY,NSATGRP)
!      REAL OERRDZ(NDZLAY,2*JPSRET)
!      INTEGER MNPWCL  (NSATGRP)
!      INTEGER MPWCLNH (NDZLAY,NSATGRP)

REAL(KIND=JPRB),ALLOCATABLE:: RADPRE(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MNDZL(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MDZLNH(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MDZLNL(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: VDZCOR(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: OERRDZ(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MNPWCL(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MPWCLNH(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: MPWCLNL(:,:)

REAL(KIND=JPRB),ALLOCATABLE:: TMINRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: TMAXRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: QMAXRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: QMINRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: O3MAXRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: O3MINRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: O3CLRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: TOVSCVBG(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: TOVSCVER(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: TOVSCVX(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: TOVSCVX5(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NVATOVINDX(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NVATOVOFF(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NVALCHAN(:,:)
REAL(KIND=JPRB) :: TVTSBGE_LAND
REAL(KIND=JPRB) :: TVTSBGE_SEA
REAL(KIND=JPRB) :: TVTSBGE_ICE
INTEGER(KIND=JPIM) :: MBGE_SATID_TOVS ,MBGE_SATID_ATOVS ,MBGE_SATID_SSMI
INTEGER(KIND=JPIM) :: MBGE_RTCOEF_TOVS,MBGE_RTCOEF_ATOVS,MBGE_RTCOEF_SSMI

INTEGER(KIND=JPIM) :: NHULAY
INTEGER(KIND=JPIM) :: NJPPF , NJPNSAT
REAL(KIND=JPRB) :: OERRPWCREL
REAL(KIND=JPRB) :: ORERPWC

INTEGER(KIND=JPIM), PARAMETER :: JPFLAY=14
INTEGER(KIND=JPIM), PARAMETER :: JPSLAY=7
INTEGER(KIND=JPIM), PARAMETER :: JPSRET=3

! Define SATOB methods numbering
INTEGER(KIND=JPIM), PARAMETER :: MXMETHOD         = 5
INTEGER(KIND=JPIM), PARAMETER :: MMETHOD_WVCL     = 0
INTEGER(KIND=JPIM), PARAMETER :: MMETHOD_IR       = 1
INTEGER(KIND=JPIM), PARAMETER :: MMETHOD_VIS      = 2
INTEGER(KIND=JPIM), PARAMETER :: MMETHOD_WVMIX    = 3
INTEGER(KIND=JPIM), PARAMETER :: MMETHOD_COM_SPEC = 4
INTEGER(KIND=JPIM), PARAMETER :: MMETHOD_WVMW     = 5
CHARACTER(LEN=8), PARAMETER :: CHMETHOD(0:MXMETHOD) = &
 & (/'WVCL    ','IR      ','VIS     ','WVMIX   ','COM_CHAN','WVMW    '/)  

! Define Geostationary Satellite names
INTEGER(KIND=JPIM), PARAMETER :: MXGEOSATN         = 4
INTEGER(KIND=JPIM), PARAMETER :: MGEOSATN_METEOSAT = 0
INTEGER(KIND=JPIM), PARAMETER :: MGEOSATN_GMS      = 1
INTEGER(KIND=JPIM), PARAMETER :: MGEOSATN_GOES     = 2
INTEGER(KIND=JPIM), PARAMETER :: MGEOSATN_XXXX     = 3
INTEGER(KIND=JPIM), PARAMETER :: MGEOSATN_INDSAT   = 4
CHARACTER(LEN=8), PARAMETER :: CHGEOSATN(0:MXGEOSATN) = &
 & (/'METEOSAT','GMS     ','GOES    ','XXXX    ','INDSAT  '/)  

! Add pointer arrays which define which satellite series, id's and 
! subtypes are in the CMA. Also variables for passing dimension 
! information into SUADVAR. An id_list array is also included
! which contains corresponding pointers for rttov numbers.

INTEGER(KIND=JPIM)  :: MSATDIM, MSUBDIM
INTEGER(KIND=JPIM)  :: MNSERIES
INTEGER(KIND=JPIM)  :: MEMIS_SW
INTEGER(KIND=JPIM), ALLOCATABLE :: MKSERIES(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MNSATID(:),   MNSUBTYPE(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MKSATID(:,:), MKSUBTYPE(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MBSATID(:,:), MBSUBTYPE(:,:)

! Define series numbering.
INTEGER(KIND=JPIM), PARAMETER :: MXSERIES         =6
INTEGER(KIND=JPIM), PARAMETER :: MSERIES_NOAA     =1
INTEGER(KIND=JPIM), PARAMETER :: MSERIES_DMSP     =2
INTEGER(KIND=JPIM), PARAMETER :: MSERIES_METEOSAT =3
INTEGER(KIND=JPIM), PARAMETER :: MSERIES_GOES     =4
INTEGER(KIND=JPIM), PARAMETER :: MSERIES_GMS      =5
INTEGER(KIND=JPIM), PARAMETER :: MSERIES_NASA     =6
CHARACTER(LEN=8), PARAMETER :: CHSERIES(1:MXSERIES) = &
 & (/'NOAA    ','DMSP    ','METEOSAT','GOES    ','GMS     ','NASA    '/)  

! Define sensor numbering.
INTEGER(KIND=JPIM), PARAMETER :: MXSENSOR         =30
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_HIRS     = 0
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_MSU      = 1
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_SSU      = 2
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_AMSUA    = 3
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_AMSUB    = 4
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_SSMI     = 6
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_VTPR1    = 7
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_VTPR2    = 8
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_METEOSAT =20
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_MSG_HR   =21
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_AIRS     =11
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_GOESIMG  =22
CHARACTER(LEN=8), PARAMETER :: CHSENSOR(0:MXSENSOR) = &
 & (/'HIRS    ','MSU     ','SSU     ','AMSUA   ','AMSUB   ','        '&
 & ,'SSMI    ','VTPR1   ','VTPR2   ','        ','        '&
 & ,'AIRS    ','        ','        ','        ','        '&
 & ,'        ','        ','        ','        ','METEOSAT'&
 & ,'MSG     ','GOESIMG ','        ','        ','        '&
 & ,'        ','        ','        ','        ','        '/)  

! Define channel numbering offsets, by sensor.
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_CHANOFFL(0:MXSENSOR)= &
 & (/0,20,24,27,42,0,0,0,8,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0/)  
INTEGER(KIND=JPIM), PARAMETER :: MSENSOR_CHANCOUNT(0:MXSENSOR)= &
 & (/20,4,3,15,5,0,7,8,8,0,0,2378,0,0,0,0,0,0,0,0,2,8,4,0,0,0,0,0,0,0,0/)  
! AIRS could be 2378 or 324 ?

! Define for which sensors cloudy radiance calculations should be performed.
LOGICAL :: LCLD_RTCALC(0:MXSENSOR)= &
 & (/.TRUE.,.TRUE. ,.FALSE.,.TRUE. ,.FALSE.,.FALSE.,&
 & .TRUE. ,.TRUE. ,.TRUE. ,.FALSE.,.FALSE.,&
 & .TRUE.,.FALSE.,.FALSE.,.FALSE.,.FALSE.,&
 & .FALSE.,.FALSE.,.FALSE.,.FALSE.,.TRUE.,&
 & .FALSE.,.FALSE.,.FALSE.,.FALSE.,.FALSE.,&
 & .FALSE.,.FALSE.,.FALSE.,.FALSE.,.FALSE./)  

! Define table for administration of sat-ID, sensor and codetype...
TYPE satgrp_t
INTEGER(KIND=JPIM)         :: bufrid                   ! BUFR Satellite Identifier
INTEGER(KIND=JPIM)         :: codetype                 ! Obs codetype (as in ODB)
INTEGER(KIND=JPIM)         :: sensor                   ! Sensor (as defined above)
INTEGER(KIND=JPIM)         :: satgroup                 ! Satellite data group number
INTEGER(KIND=JPIM)         :: rtid                     ! SatID used by RTTOV
INTEGER(KIND=JPIM)         :: rtseries                 ! Series (as defined above)
INTEGER(KIND=JPIM)         :: rtsubtype                ! Subtype (see getsatid)
INTEGER(KIND=JPIM)         :: rtcoef_pos               ! Pointer to RT-coefficients
INTEGER(KIND=JPIM)         :: rtid_ix                  ! SatID index (for getbias)
INTEGER(KIND=JPIM)         :: rtseries_ix              ! Series index (for getbias)
INTEGER(KIND=JPIM)         :: rtsubtype_ix             ! Subtype index (for getbias)
INTEGER(KIND=JPIM)         :: nrtchannels              ! No. of channels, this sensor
INTEGER(KIND=JPIM),POINTER :: rtchan_list(:)           ! Chans that RTTOV can compute
END TYPE satgrp_t
TYPE(satgrp_t), ALLOCATABLE :: SATGRP_TABLE(:)  ! Sat data group admin table
INTEGER(KIND=JPIM) :: NSATGRP                            ! Size of SATGRP_TABLE

! Define table for administration of SATOB sat-ID, codetype...
TYPE satobgrp_t
INTEGER(KIND=JPIM)         :: bufrid                   ! BUFR Satellite Identifier
INTEGER(KIND=JPIM)         :: codetype                 ! Obs codetype (as in ODB)
INTEGER(KIND=JPIM)         :: method                   ! Computational method
INTEGER(KIND=JPIM)         :: satgroup                 ! Satellite data group number
INTEGER(KIND=JPIM)         :: ipcor                    ! Index of correction model
LOGICAL           :: asym_fgcheck             ! Asymmetric FG-check on/off
CHARACTER(LEN=16) :: obs_oper                 ! Obs operator method 
REAL(KIND=JPRB)            :: sigma                    ! Sigma used for obs operator
REAL(KIND=JPRB)            :: zrejmod_factor           ! Factor for fg check tuning
REAL(KIND=JPRB)            :: oerr_factor              ! Factor for obs error tuning

INTEGER(KIND=JPIM)         :: rtid                     ! SatID used by RTTOV
INTEGER(KIND=JPIM)         :: rtseries                 ! Series (as defined above)
INTEGER(KIND=JPIM)         :: rtsubtype                ! Subtype (see getsatid)
INTEGER(KIND=JPIM)         :: rtcoef_pos               ! Pointer to RT-coefficients
END TYPE satobgrp_t
TYPE(satobgrp_t), ALLOCATABLE :: SATOBGRP_TABLE(:) ! SATOB data group table
INTEGER(KIND=JPIM) :: NSATOBGRP                          ! Size of SATGRP_TABLE

!     ------------------------------------------------------------------

END MODULE YOMTVRAD
