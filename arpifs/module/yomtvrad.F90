MODULE YOMTVRAD


#include "tsmbkind.h"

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
!     MNRCH   : ACTUAL NUMBER OF CHANNELS USED FOR EACH TOVS CATEGORY
!     MCHNUM  : CHANNEL NUMBERS (NUMEROS) USED FOR EACH TOVS CATEGORY
!               FOR CLEAR RADIANCES IN EACH TOVS CATEGORY.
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
!      INTEGER MNRCH  (NSATGRP)
!      INTEGER MCHNUM (NMXTCHU,NSATGRP)

!      INTEGER MNDZL  (NSATGRP)
!      INTEGER MDZLNH (NDZLAY,NSATGRP)
!      INTEGER MDZLNL (NDZLAY,NSATGRP)
!      REAL VDZCOR(NDZLAY,NDZLAY,NSATGRP)
!      REAL OERRDZ(NDZLAY,2*JPSRET)
!      INTEGER MNPWCL  (NSATGRP)
!      INTEGER MPWCLNH (NDZLAY,NSATGRP)

REAL_B,ALLOCATABLE:: RADPRE(:)
INTEGER_M,ALLOCATABLE:: MNRCH(:)
INTEGER_M,ALLOCATABLE:: MCHNUM(:,:)

INTEGER_M,ALLOCATABLE:: MNDZL(:)
INTEGER_M,ALLOCATABLE:: MDZLNH(:,:)
INTEGER_M,ALLOCATABLE:: MDZLNL(:,:)
REAL_B,ALLOCATABLE:: VDZCOR(:,:,:)
REAL_B,ALLOCATABLE:: OERRDZ(:,:)
INTEGER_M,ALLOCATABLE:: MNPWCL(:)
INTEGER_M,ALLOCATABLE:: MPWCLNH(:,:)
INTEGER_M,ALLOCATABLE:: MPWCLNL(:,:)

REAL_B,ALLOCATABLE:: TMINRT(:)
REAL_B,ALLOCATABLE:: TMAXRT(:)
REAL_B,ALLOCATABLE:: QMAXRT(:)
REAL_B,ALLOCATABLE:: QMINRT(:)
REAL_B,ALLOCATABLE:: O3MAXRT(:)
REAL_B,ALLOCATABLE:: O3MINRT(:)
REAL_B,ALLOCATABLE:: O3CLRT(:)
REAL_B,ALLOCATABLE:: TOVSCVBG(:,:)
REAL_B,ALLOCATABLE:: TOVSCVER(:,:)
REAL_B,ALLOCATABLE:: TOVSCVX(:,:)
REAL_B,ALLOCATABLE:: TOVSCVX5(:,:)
INTEGER_M,ALLOCATABLE:: NVATOVINDX(:)
INTEGER_M,ALLOCATABLE:: NVATOVOFF(:)
INTEGER_M,ALLOCATABLE:: NVALCHAN(:,:)
REAL_B :: TVTSBGE_LAND
REAL_B :: TVTSBGE_SEA
REAL_B :: TVTSBGE_ICE
INTEGER_M :: MBGE_SATID_TOVS ,MBGE_SATID_ATOVS ,MBGE_SATID_SSMI
INTEGER_M :: MBGE_RTCOEF_TOVS,MBGE_RTCOEF_ATOVS,MBGE_RTCOEF_SSMI

INTEGER_M :: NHULAY
INTEGER_M :: NJPPF , NJPNSAT
REAL_B :: OERRPWCREL
REAL_B :: ORERPWC

INTEGER_M, PARAMETER :: JPFLAY=14
INTEGER_M, PARAMETER :: JPSLAY=7
INTEGER_M, PARAMETER :: JPSRET=3

! Define SATOB methods numbering
INTEGER_M, PARAMETER :: MXMETHOD         = 5
INTEGER_M, PARAMETER :: MMETHOD_WVCL     = 0
INTEGER_M, PARAMETER :: MMETHOD_IR       = 1
INTEGER_M, PARAMETER :: MMETHOD_VIS      = 2
INTEGER_M, PARAMETER :: MMETHOD_WVMIX    = 3
INTEGER_M, PARAMETER :: MMETHOD_COM_SPEC = 4
INTEGER_M, PARAMETER :: MMETHOD_WVMW     = 5
CHARACTER(LEN=8), PARAMETER :: CHMETHOD(0:MXMETHOD) = &
   & (/'WVCL    ','IR      ','VIS     ','WVMIX   ','COM_CHAN','WVMW    '/)

! Define Geostationary Satellite names
INTEGER_M, PARAMETER :: MXGEOSATN         = 4
INTEGER_M, PARAMETER :: MGEOSATN_METEOSAT = 0
INTEGER_M, PARAMETER :: MGEOSATN_GMS      = 1
INTEGER_M, PARAMETER :: MGEOSATN_GOES     = 2
INTEGER_M, PARAMETER :: MGEOSATN_XXXX     = 3
INTEGER_M, PARAMETER :: MGEOSATN_INDSAT   = 4
CHARACTER(LEN=8), PARAMETER :: CHGEOSATN(0:MXGEOSATN) = &
   & (/'METEOSAT','GMS     ','GOES    ','XXXX    ','INDSAT  '/)

! Add pointer arrays which define which satellite series, id's and 
! subtypes are in the CMA. Also variables for passing dimension 
! information into SUADVAR. An id_list array is also included
! which contains corresponding pointers for rttov numbers.

INTEGER_M  :: MSATDIM, MSUBDIM
INTEGER_M  :: MNSERIES
INTEGER_M  :: MEMIS_SW
INTEGER_M, ALLOCATABLE :: MKSERIES(:)
INTEGER_M, ALLOCATABLE :: MNSATID(:),   MNSUBTYPE(:)
INTEGER_M, ALLOCATABLE :: MKSATID(:,:), MKSUBTYPE(:,:)
INTEGER_M, ALLOCATABLE :: MBSATID(:,:), MBSUBTYPE(:,:)

! Define series numbering.
INTEGER_M, PARAMETER :: MXSERIES         =6
INTEGER_M, PARAMETER :: MSERIES_NOAA     =1
INTEGER_M, PARAMETER :: MSERIES_DMSP     =2
INTEGER_M, PARAMETER :: MSERIES_METEOSAT =3
INTEGER_M, PARAMETER :: MSERIES_GOES     =4
INTEGER_M, PARAMETER :: MSERIES_GMS      =5
INTEGER_M, PARAMETER :: MSERIES_NASA     =6
CHARACTER(LEN=8), PARAMETER :: CHSERIES(1:MXSERIES) = &
   & (/'NOAA    ','DMSP    ','METEOSAT','GOES    ','GMS     ','NASA    '/)

! Define sensor numbering.
INTEGER_M, PARAMETER :: MXSENSOR         =30
INTEGER_M, PARAMETER :: MSENSOR_HIRS     = 0
INTEGER_M, PARAMETER :: MSENSOR_MSU      = 1
INTEGER_M, PARAMETER :: MSENSOR_SSU      = 2
INTEGER_M, PARAMETER :: MSENSOR_AMSUA    = 3
INTEGER_M, PARAMETER :: MSENSOR_AMSUB    = 4
INTEGER_M, PARAMETER :: MSENSOR_SSMI     = 6
INTEGER_M, PARAMETER :: MSENSOR_VTPR1    = 7
INTEGER_M, PARAMETER :: MSENSOR_VTPR2    = 8
INTEGER_M, PARAMETER :: MSENSOR_METEOSAT =20
INTEGER_M, PARAMETER :: MSENSOR_AIRS     =11
INTEGER_M, PARAMETER :: MSENSOR_GOESIMG  =22
CHARACTER(LEN=8), PARAMETER :: CHSENSOR(0:MXSENSOR) = &
   & (/'HIRS    ','MSU     ','SSU     ','AMSUA   ','AMSUB   ','        '&
   &             ,'SSMI    ','VTPR1   ','VTPR2   ','        ','        '&
   &             ,'AIRS    ','        ','        ','        ','        '&
   &             ,'        ','        ','        ','        ','METEOSAT'&
   &             ,'        ','GOESIMG ','        ','        ','        '&
   &             ,'        ','        ','        ','        ','        '/)

! Define channel numbering offsets, by sensor.
INTEGER_M, PARAMETER :: MSENSOR_CHANOFFL(0:MXSENSOR)= &
 &  (/0,20,24,27,42,0,0,0,8,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0/)

! Define for which sensors cloudy radiance calculations should be performed.
LOGICAL :: LCLD_RTCALC(0:MXSENSOR)= &
 &  (/.TRUE.,.TRUE. ,.FALSE.,.TRUE. ,.FALSE.,.FALSE.,&
 &           .TRUE. ,.TRUE. ,.TRUE. ,.FALSE.,.FALSE.,&
 &           .TRUE.,.FALSE.,.FALSE.,.FALSE.,.FALSE.,&
 &           .FALSE.,.FALSE.,.FALSE.,.FALSE.,.TRUE.,&
 &           .FALSE.,.FALSE.,.FALSE.,.FALSE.,.FALSE.,&
 &           .FALSE.,.FALSE.,.FALSE.,.FALSE.,.FALSE./)

! Define table for administration of sat-ID, sensor and codetype...
TYPE satgrp_t
  INTEGER_M         :: bufrid                   ! BUFR Satellite Identifier
  INTEGER_M         :: codetype                 ! Obs codetype (as in ODB)
  INTEGER_M         :: sensor                   ! Sensor (as defined above)
  INTEGER_M         :: satgroup                 ! Satellite data group number
  INTEGER_M         :: rtid                     ! SatID used by RTTOV
  INTEGER_M         :: rtseries                 ! Series (as defined above)
  INTEGER_M         :: rtsubtype                ! Subtype (see getsatid)
  INTEGER_M         :: rtcoef_pos               ! Pointer to RT-coefficients
  INTEGER_M         :: rtid_ix                  ! SatID index (for getbias)
  INTEGER_M         :: rtseries_ix              ! Series index (for getbias)
  INTEGER_M         :: rtsubtype_ix             ! Subtype index (for getbias)
END TYPE satgrp_t
TYPE(satgrp_t), ALLOCATABLE :: SATGRP_TABLE(:)  ! Sat data group admin table
INTEGER_M :: NSATGRP                            ! Size of SATGRP_TABLE

! Define table for administration of SATOB sat-ID, codetype...
TYPE satobgrp_t
  INTEGER_M         :: bufrid                   ! BUFR Satellite Identifier
  INTEGER_M         :: codetype                 ! Obs codetype (as in ODB)
  INTEGER_M         :: method                   ! Computational method
  INTEGER_M         :: satgroup                 ! Satellite data group number
  INTEGER_M         :: ipcor                    ! Index of correction model
  LOGICAL           :: asym_fgcheck             ! Asymmetric FG-check on/off
  CHARACTER(LEN=16) :: obs_oper                 ! Obs operator method 
  REAL_B            :: sigma                    ! Sigma used for obs operator
  REAL_B            :: zrejmod_factor           ! Factor for fg check tuning
  REAL_B            :: oerr_factor              ! Factor for obs error tuning

  INTEGER_M         :: rtid                     ! SatID used by RTTOV
  INTEGER_M         :: rtseries                 ! Series (as defined above)
  INTEGER_M         :: rtsubtype                ! Subtype (see getsatid)
  INTEGER_M         :: rtcoef_pos               ! Pointer to RT-coefficients
END TYPE satobgrp_t
TYPE(satobgrp_t), ALLOCATABLE :: SATOBGRP_TABLE(:) ! SATOB data group table
INTEGER_M :: NSATOBGRP                          ! Size of SATGRP_TABLE

!     ------------------------------------------------------------------

END MODULE YOMTVRAD
