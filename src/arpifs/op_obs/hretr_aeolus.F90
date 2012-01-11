SUBROUTINE HRETR_AEOLUS(KDLEN,KDBDY,KSET,YDGOM)

!**** *HRETR_AEOLUS* - Retrievals from Aeolus L2B Processor

!     B.KRZEMINSKI             ECMWF          15/Oct/2010
!     Based on HRETR from CY36R4

!     PURPOSE
!     -------

!     Treats one set of observations and performs the following tasks:
!   1. Prepare for interpolation in vertical
!   2. Convert height vertical coordinates to pressure
!   3. Check contents of observation array, for consistency, or reject
!   4. Aeolus retrievals
!      4.1 Prepare AUXMET data
!      4.2 Compute L2B retrievals
!      4.3 Store retrievals in ODB

!**   INTERFACE
!     ---------
!     *CALL* *HRETR_AEOLUS(KDLEN,KDBDY,KSET)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY = Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)

!        HRETR_AEOLUS is called from TASKOB

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!        PREINT  - Prepare interpolation
!        PREINTS - Prepare interpolation, surface
!        QNEGLIM - Remove negative specific humidity
!        PPOBSA  - Equivalents of observed values

!**   MODIFICATIONS
!     -------------
!     Blazej Krzeminski 15/Oct/2010: first version, copied from 36r4 HRETR.F90
!     Alan Geer         23/Mar/2011: Preints interface modified
!     J. Hague:         21-Mar-2011: YDGOM Derived type added
!     Alan Geer         13-Jun-2011: Clean gom/gom5 code duplication
!     ------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMDIMO  , ONLY : NLSAT
USE YOMCT0   , ONLY : LCANARI
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,&
 & RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,&
 & RGAMD    ,RG
USE YOMVAR   , ONLY : NUPTRA, LAEOLUSAMD
USE YOMOBS   , ONLY : LMFSCREEN, LCACHMT
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MTSLSET
USE YOMCOCTP , ONLY : NAIREP   ,NPILOT   ,NDWLPCD
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI     ,RADIANS
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,&
 & RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,RTWAT_RTICE_R      ,&
 & RTWAT_RTICECU_R
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF, NGEMS
USE YOMDB
USE AEOLUS_PROCESSING_MOD, only: aeolus_getamd, aeolus_l2bp_wrapper

USE GOMS_MIX , ONLY : TYPE_GOMALL

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET

TYPE(TYPE_GOMALL), INTENT(INOUT) :: YDGOM
 
!   ZPRESH5 :   Half level pressure values at obs points of set KSET
!   ZPRESF5 :   Full level pressure values at obs points of set KSET
!   ZGEOPH5 :   Half level geopotential values at obs points of set KSET
!   ZGEOPF5 :   Full level geopotential values at obs points of set KSET
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH5,ZGEOPH5
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 : Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZALPH5  :   Coefficients of the hydrostatics (see GPXYB)
!   ZLNPR5  :   LOG. of the ratio of pressure (see GPXYB)
!   ZDELP5  :   Pressure diff. across layers (see GPXYB)
!   ZRDELP5 :   Inverse of the above
!   ZRTGR5  :   For press. grad. term and ene. conv. (see GPXYB) -
!   ZRPRE5  :   Inverse of pressure
!   ZRPP5   :   Inverse of P(j)*P(j+1)
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) ::&
 & ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5  

!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZOROG5  :   Model orography at obs points
!   ZCI5    :   Sea-ice fraction
!   ZU05    :   U-COMP OCEAN CURRENT
!   ZV05    :   V-COMP OCEAN CURRENT
!   ZU10N5  :   U-COMP 10M NEUTRAL WIND
!   ZV10N5  :   V-COMP 10M NEUTRAL WIND 
!   ZCHN5   :   WAVE CHARNOCK
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZCI5,&
                                  &  ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
                                  &  ZSST5,ZLS5,ZAL5

!   Model surface fields, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05

!   Effective cloud top and effective cloud effective emissivity
REAL(KIND=JPRB), DIMENSION(KDLEN,3) :: ZEFF_PTOP,ZEFF_NE

!   Variables for the surface layer observation operators
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL(KIND=JPRB), DIMENSION(KDLEN,2) :: ZES5
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC/CSW/CRW/CGW at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) ::&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5, &
 & ZCSWF5,ZCRWF5,ZCGWF5

!   Model RH at observation points
!   Via post-processed interpolation at full-model level pressures
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZRHF5

!   ZINTHUV :   Interpolation height, for surface wind data
!   ZUV10M5 :   10-m wind
!   ZZ0SCAT : A model surface field, at observation points
INTEGER(KIND=JPIM), PARAMETER :: IDBDY2=2
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZINTHUV
REAL(KIND=JPRB), DIMENSION(KDLEN,IDBDY2) :: ZUV10M5
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZZ0SCAT

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZCP5,ZRF5,ZKAP5

INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT

REAL(KIND=JPRB), ALLOCATABLE :: ZPS5(:),ZTQOPP5(:,:,:),ZPRES(:,:)

!   Parameters/arrays of the interface to ADVAR:
!   JP1DIN/OUT: LENGTH OF THE INPUT/OUTPUT ARRAY OF ADVAR

! For TOVS radiances
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:), ZVPOBS(:,:), ZOBSC(:,:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZTBCLR(:,:)  ! Model clear brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZTBTOT(:,:)  ! Model total brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZCLDLEV(:,:) ! Cloud level (AIRS&IASI)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUSFC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ICLDFLG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZOMF(:,:), ZXPRED(:,:)

! For ozone bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLAR(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVAROUT(:,:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: IC2I(:,:)
LOGICAL, ALLOCATABLE :: LLQCATLAS(:)


! For AIRS neural network bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZOBS(:,:), ZNNBIAS(:,:)

!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
!   ZRADCLDLEV overcast radiances at every level        
!   ZCHAN: Channel for RT mean layer SATOBS
!   ZXDUM: Dummy argument
REAL(KIND=JPRB), ALLOCATABLE :: ZW(:,:), ZTAU(:,:,:), ZRADCLDLEV(:,:,:), ZCHAN(:,:), ZXDUM(:,:),  &
 & ZT2M5(:),ZQ2M5(:),ZCTOP5(:),ZCAMT5(:)  

! Other local variables

INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,ICDTYP,IGRP,&
 & IS,INFO(1),IRET,&
 & ITSLOT,ISENSOR_GETDB
INTEGER(KIND=JPIM) :: JOBS
! add ipnlv integer array , zrhmin, zrhmax, ZPRH,ZPES for inversion of radar reflectivities
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IVAR
REAL(KIND=JPRB) :: ZPRED(8,1)
! end of adding variables for reflectivities
REAL(KIND=JPRB) :: ZINFO(1)
LOGICAL :: LL_AIREP,&
 & LL_SFC_OP, LL_MF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE (TYPE_GEMSPROF), DIMENSION(KDLEN,NGEMS) :: YLGEMSPROF5
REAL(KIND=JPRB), TARGET :: Z_MODELPROF(KDLEN,NGEMS,NFLEVG)
REAL(KIND=JPRB), TARGET :: Z_RTTOVPROF(KDLEN,NGEMS,NLSAT)
INTEGER(KIND=JPIM) :: JLEN,IGEMS
REAL(KIND=JPRB), PARAMETER :: ZHSAT_AQUA=705000.0_JPRB  ! Nominal satellite altitude aqua


INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"
!#include "aeolus_processing_mod.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsas.intfb.h"
#include "preint.intfb.h"
#include "preints.intfb.h"
#include "fcobs.h"
#include "fcttrm.h"
#include "fcttre.h"

#include "openmp_obs.h"

!*
!     ------------------------------------------------------------------
!*
!        1.       Introduction
!                 ------------

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',0,ZHOOK_HANDLE)

!*          1.0   Parameters of this set
ILEN     = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)
ITSLOT   = MTSLSET(KSET)

ZPRED=0.0_JPRB

DO JLEN=1,KDLEN
  DO IGEMS=1,NGEMS
    YLGEMSPROF5(JLEN,IGEMS)%MODELPROF => Z_MODELPROF(JLEN,IGEMS,:)
    YLGEMSPROF5(JLEN,IGEMS)%RTTOVPROF => Z_RTTOVPROF(JLEN,IGEMS,:)
  ENDDO
ENDDO

!           1.0.1 Get actual series and satid number

ISENSOR_GETDB = -1

!*          1.0.2 Initialize ODB

CALL GETDB('HRETR_AEOLUS', NUPTRA, IRET, INFO, 0, ZINFO,0, &
& KSET, ITSLOT, -1, IOBSTYPE, NDWLPCD, ISENSOR_GETDB)

IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HRETR_AEOLUS', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.1   Switches

!*          1.1.1 Types of TOVS/RAD1C/SSMI/REO3 processing
LL_AIREP= IOBSTYPE    == NAIREP

!*          1.1.2 Are surface/cloud/radiance operators required or not

LL_SFC_OP=.FALSE.

!*          1.1.2.1 Aeolus AMD requires 10-m wind
!                   Current obstype for Aeolus is PILOT

LL_SFC_OP = ( LAEOLUSAMD ) .AND. ANY(IOBSTYPE == (/NPILOT/))

!*          1.1.3 Meteo-France case

LL_MF=LMFSCREEN .OR. LCANARI

!*          1.2   Interpolation preparation

!*          1.2.1 Upper-air



! standard vertical profile routine

CALL PREINT(KDLEN,ILEN,KSET,ZOROG5,&
    & ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
    & ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
    & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
    & ZCSWF5,ZCRWF5,ZCGWF5,&
    & ZTSTAR5,ZT05,&
    & ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
    & ZRPRE5,ZRPP5,YDGOM,YDGEMSPROF5=YLGEMSPROF5)  


!*          1.2.2 Surface (normally not required)

IF(LL_SFC_OP) CALL PREINTS(KDLEN,ILEN,KSET,&
 & ZPRESH5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,ZTS5,ZSST5,ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
 & ZRF5,ZWS5,ZVEG5,ZCI5,ZWL5,ZSN5,ZSLM5,ZZ05,&
 & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
 & ZRI5,ZBN5,ZBM5,ZBH5,ZLS5,ZAL5,ZLNPR5,ZALPH5,YDGOM)  

!*          1.2.3 Radiance

ZEFF_PTOP(:,:)=RMDI        
ZEFF_NE(:,:)=RMDI                                       


!*          1.2.4 Aeolus Level-2B processing
IF(IOBSTYPE == NPILOT)THEN
  JOBS = 1
  ICDTYP=ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
  IF(ICDTYP == NDWLPCD)THEN

    ! Compute RH and 10-m wind etc

!   Compute relative humidity
    ICOUNT(1:ILEN)=NFLEVG
    CALL PPOBSA(KDLEN,ILEN,NFLEVG,'H',IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
 & ZPRESF5,ZOROG5,&
 & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
 & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
 & 1,ZRHF5,YDGOM)  
! Argument 7 is pressure of requested output - here full model level pressures.
! Argument 3 is second dimension of Argument 7.

!   Compute 10-m wind

!           Compute interpolation heights
!*          Adapt from From HOP3.5   Surface wind data
    ZUV10M5(1:ILEN,1) = RMDI 
    ZUV10M5(1:ILEN,2) = RMDI 
    ZINTHUV(1:ILEN) = 10._JPRB*RG

!*          From HOP4.5.2 Surface operators

    IF(.NOT.LL_SFC_OP) CALL ABOR1('HRETR_AEOLUS: Aeolus requires LL_SFC_OP=.T.')
    IF(.NOT.LCACHMT) THEN
      ICOUNT(1:ILEN)=1
      CALL PPOBSAS(KDLEN,ILEN,1,'U10',ZINTHUV,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZZ0SCAT,&
       & ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,ZU05,ZV05,&
       & ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,2,ZUV10M5,YDGOM)
    ELSE
       CALL ABOR1('HRETR_AEOLUS: CANARI sfc op not enabled for Aeolus')
    ENDIF

    ! Load arrays into odb
    CALL aeolus_getamd(ZTF5, &
&                      ZPRESH5, ZGEOPH5, &
&                      ZPRESF5, ZGEOPF5, &
&                      ZUF5,    ZVF5   , &
&                      ZQF5,    ZCLWF5 , ZCIWF5, ZCCF5, &
&                      ZRHF5,   ZUV10M5,                &
&                      ILEN,    KDLEN                   &
&                         )
    CALL aeolus_l2bp_wrapper(ILEN)
    !CALL aeolus_l2b_to_body(ILEN) !TODO: restore when odb layout is updated
  ENDIF
ENDIF



IF(ALLOCATED(ZPS5))DEALLOCATE(ZPS5)
IF(ALLOCATED(ZTAU))DEALLOCATE(ZTAU)
IF(ALLOCATED(ZRADCLDLEV))DEALLOCATE(ZRADCLDLEV)
IF(ALLOCATED(ZTQOPP5))DEALLOCATE(ZTQOPP5)
IF(ALLOCATED(ZPRES))DEALLOCATE(ZPRES)
IF(ALLOCATED(ZVPOBS))DEALLOCATE(ZVPOBS)
IF(ALLOCATED(ZVARBC))DEALLOCATE(ZVARBC)
IF(ALLOCATED(ZXPRED))DEALLOCATE(ZXPRED)
IF(ALLOCATED(ZOMF))DEALLOCATE(ZOMF)
IF(ALLOCATED(IXVARBC))DEALLOCATE(IXVARBC)
IF(ALLOCATED(ZTBCLR))DEALLOCATE(ZTBCLR)
IF(ALLOCATED(ZTBTOT))DEALLOCATE(ZTBTOT)
IF(ALLOCATED(ZEM5))DEALLOCATE(ZEM5)
IF(ALLOCATED(ZOBS))DEALLOCATE(ZOBS)
IF(ALLOCATED(ZVAROUT))DEALLOCATE(ZVAROUT)
IF(ALLOCATED(IC2I))DEALLOCATE(IC2I)
IF(ALLOCATED(LLQCATLAS))DEALLOCATE(LLQCATLAS)
IF(ALLOCATED(ZCLDLEV))DEALLOCATE(ZCLDLEV)
IF(ALLOCATED(ZOBSC))DEALLOCATE(ZOBSC)
IF(ALLOCATED(ICLDFLG))DEALLOCATE(ICLDFLG)
IF(ALLOCATED(ZTAUSFC))DEALLOCATE(ZTAUSFC)
IF(ALLOCATED(ZNNBIAS))DEALLOCATE(ZNNBIAS)
IF(ALLOCATED(ZT2M5))DEALLOCATE(ZT2M5)
IF(ALLOCATED(ZQ2M5))DEALLOCATE(ZQ2M5)
IF(ALLOCATED(ZCTOP5))DEALLOCATE(ZCTOP5)
IF(ALLOCATED(ZCAMT5))DEALLOCATE(ZCAMT5)
IF(ALLOCATED(ZW))DEALLOCATE(ZW)
IF(ALLOCATED(ZCHAN))DEALLOCATE(ZCHAN)
IF(ALLOCATED(ZXDUM))DEALLOCATE(ZXDUM)
IF(ALLOCATED(ZSOLAR))DEALLOCATE(ZSOLAR)


!*         14.2    Say good-bye to ODB

CALL PUTDB('HRETR_AEOLUS', NUPTRA, IRET, INFO, 0,ZINFO,0)

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',1,ZHOOK_HANDLE)
END SUBROUTINE HRETR_AEOLUS
