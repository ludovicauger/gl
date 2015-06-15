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
!     Blazej Krzeminski 15-Oct-2010: first version, copied from 36r4 HRETR.F90
!     Alan Geer         23-Mar-2011: Preints interface modified
!     J. Hague:         21-Mar-2011: YDGOM Derived type added
!     Alan Geer         13-Jun-2011: Clean gom/gom5 code duplication
!     M. Rennie         03-Jun-2011: Aeolus now codetype NDWLPCD, in obstype NLIDAR
!     M. Rennie         01-Nov-2011: Tidy-up code
!     Alan Geer         26-Mar-2012: GOM modernisation
!     ------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE SATS_MIX , ONLY : NLSAT
USE YOMCST   , ONLY : RG
USE YOMVAR   , ONLY : NUPTRA
USE YOMOBSET , ONLY : MTYPOB, MLNSET, MTSLSET
USE YOMCOCTP , ONLY : NDWLPCD
USE YOMLUN   , ONLY : NULERR
USE YOM_YGFL , ONLY : YGFL
USE YOMANCS  , ONLY : RMDI
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE YOMDB
USE AEOLUS_PROCESSING_MOD, ONLY: AEOLUS_GETAMD
USE INTDYN_MOD,ONLY : YYTXYB
USE GOM_MOD  , ONLY : TYPE_GOM

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET

TYPE(TYPE_GOM), INTENT(IN) :: YDGOM
 
!   ZPRESH5 :   Half level pressure values at obs points of set KSET
!   ZPRESF5 :   Full level pressure values at obs points of set KSET
!   ZGEOPH5 :   Half level geopotential values at obs points of set KSET
!   ZGEOPF5 :   Full level geopotential values at obs points of set KSET
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG) :: ZPRESH5,ZGEOPH5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 : Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!For GPHPRE
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,YYTXYB%NDIM) :: ZXYB5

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

!   Variables for the surface layer observation operators
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL(KIND=JPRB), DIMENSION(KDLEN,2) :: ZES5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC/CSW/CRW/CGW at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG) ::&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5, &
 & ZCSWF5,ZCRWF5,ZCGWF5

!   Model RH at observation points
!   Via post-processed interpolation at full-model level pressures
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG) :: ZRHF5

!   ZINTHUV :   Interpolation height, for surface wind data
!   ZUV10M5 :   10-m wind
!   ZZ0SCAT : A model surface field, at observation points
INTEGER(KIND=JPIM), PARAMETER :: IDBDY2=2
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZINTHUV
REAL(KIND=JPRB), DIMENSION(KDLEN,IDBDY2) :: ZUV10M5
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZZ0SCAT

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG) :: ZCP5,ZRF5,ZKAP5

INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT


! Other local variables

INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,IGRP,&
 & IS,INFO(1),IRET,&
 & ITSLOT,ISENSOR_GETDB

! end of adding variables for reflectivities
REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE (TYPE_GEMSPROF), DIMENSION(KDLEN,YGFL%NGEMS) :: YLGEMSPROF5
REAL(KIND=JPRB), TARGET :: Z_MODELPROF(KDLEN,YGFL%NGEMS,YRDIMV%NFLEVG)
REAL(KIND=JPRB), TARGET :: Z_RTTOVPROF(KDLEN,YGFL%NGEMS,NLSAT)
REAL(KIND=JPRB), TARGET :: Z_QPROF(KDLEN,YGFL%NGEMS,YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: JLEN,IGEMS


#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "ppobsa.intfb.h"
#include "ppobsas.intfb.h"
#include "preint.intfb.h"
#include "preints.intfb.h"
#include "openmp_obs.h"

!        1.       Introduction
!                 ------------

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',0,ZHOOK_HANDLE)
ASSOCIATE(NGEMS=>YGFL%NGEMS, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG)

!*          1.0   Parameters of this set
ILEN     = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)
ITSLOT   = MTSLSET(KSET)


DO JLEN=1,KDLEN
  DO IGEMS=1,NGEMS
    YLGEMSPROF5(JLEN,IGEMS)%MODELPROF => Z_MODELPROF(JLEN,IGEMS,:)
    YLGEMSPROF5(JLEN,IGEMS)%RTTOVPROF => Z_RTTOVPROF(JLEN,IGEMS,:)
    YLGEMSPROF5(JLEN,IGEMS)%QPROF     => Z_QPROF(JLEN,IGEMS,:)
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


!*          1.2   Interpolation preparation

!*          1.2.1 Upper-air



! standard vertical profile routine

CALL PREINT(KDLEN,1,ILEN,KSET,ZOROG5,&
    & ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
    & ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
    & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
    & ZCSWF5,ZCRWF5,ZCGWF5,&
    & ZTSTAR5,ZT05,&
    & ZXYB5,&
    & YDGOM,YDGEMSPROF5=YLGEMSPROF5)  


!*          1.2.2 Surface

CALL PREINTS(KDLEN,1,ILEN,KSET,&
 & ZPRESH5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,ZTS5,ZSST5,ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
 & ZRF5,ZWS5,ZVEG5,ZCI5,ZWL5,ZSN5,ZSLM5,ZZ05,&
 & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
 & ZRI5,ZBN5,ZBM5,ZBH5,ZLS5,ZAL5,&
 & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
 & YDGOM)  


!*          1.2.4 Aeolus Level-2B processing


! Compute RH and 10-m wind etc

!   Compute relative humidity
ICOUNT(1:ILEN)=NFLEVG
CALL PPOBSA(KDLEN,ILEN,NFLEVG,'H',IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
  & ZPRESF5,ZOROG5,&
  & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
  & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
  & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
  & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
  & 1,ZRHF5)  
! Argument 7 is pressure of requested output - here full model level pressures.
! Argument 3 is second dimension of Argument 7.

!   Compute 10-m wind

!           Compute interpolation heights
!*          Adapt from From HOP3.5   Surface wind data
ZUV10M5(1:ILEN,1) = RMDI 
ZUV10M5(1:ILEN,2) = RMDI 
ZINTHUV(1:ILEN) = 10._JPRB*RG

!*          From HOP4.5.2 Surface operators

ICOUNT(1:ILEN)=1
CALL PPOBSAS(KDLEN,ILEN,1,'U10',ZINTHUV,IOBSTYPE,ICOUNT,NFLEVG,&
    & ZZ0SCAT,&
    & ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,ZU05,ZV05,&
    & ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,2,ZUV10M5)



! Load arrays into odb
CALL AEOLUS_GETAMD(ZTF5, &
  &                ZPRESH5, ZGEOPH5, &
  &                ZPRESF5, ZGEOPF5, &
  &                ZUF5,    ZVF5   , &
  &                ZQF5,    ZCLWF5 , ZCIWF5, ZCCF5, &
  &                ZRHF5,   ZUV10M5,                &
  &                ILEN,    KDLEN                   &
  &                 )

!*         14.2    Say good-bye to ODB

CALL PUTDB('HRETR_AEOLUS', NUPTRA, IRET, INFO, 0,ZINFO,0)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HRETR_AEOLUS
