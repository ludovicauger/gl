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
!     Alan Geer         09-Jun-2015: Pre-OOPS cleaning - introduce GOM_PLUS
!     ------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCST   , ONLY : RG
USE YOMVAR   , ONLY : NUPTRA
USE YOMOBSET , ONLY : MTYPOB, MLNSET, MTSLSET
USE YOMCOCTP , ONLY : NDWLPCD
USE YOMLUN   , ONLY : NULERR
USE YOM_YGFL , ONLY : YGFL
USE YOMANCS  , ONLY : RMDI
USE YOMDB
USE AEOLUS_PROCESSING_MOD, ONLY: AEOLUS_GETAMD
USE INTDYN_MOD,ONLY : YYTXYB
USE GOM_MOD  , ONLY : TYPE_GOM
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, GOM_PLUS_CREATE, GOM_PLUS_DESTROY, IH

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET

TYPE(TYPE_GOM), INTENT(INOUT) :: YDGOM ! AJGDB due to gom_plus::rotate_uv temporarily in preint.F90
 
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

INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT

! Other local variables
INTEGER(KIND=JPIM) :: IPOSM(KDLEN), JOBS

INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,IGRP,&
 & IS,INFO(1),IRET,&
 & ITSLOT,ISENSOR_GETDB

! end of adding variables for reflectivities
REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE(TYPE_GOM_PLUS) :: YGP5


#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "ppobsa.intfb.h"
#include "ppobsas.intfb.h"
#include "openmp_obs.h"

!        1.       Introduction
!                 ------------

IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',0,ZHOOK_HANDLE)
ASSOCIATE(NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG)

!*          1.0   Parameters of this set
ILEN     = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)
ITSLOT   = MTSLSET(KSET)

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

! ------------------------------------------------------------------
! Extract model profiles from GOMS, reconstruct other model variables
! and make interpolation preparations
DO JOBS = 1,KDLEN
  IPOSM(JOBS) = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
ENDDO
CALL GOM_PLUS_CREATE(YGP5,YDGOM,KDLEN,IPOSM,IOBSTYPE,LD_SURF=.TRUE.)

!*          1.2.4 Aeolus Level-2B processing


! Compute RH and 10-m wind etc

!   Compute relative humidity
ICOUNT(1:ILEN)=NFLEVG
CALL PPOBSA(KDLEN,ILEN,NFLEVG,'H',IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
  & YGP5%PRESF(:,:,IH),YGP5%OROG(:,IH),&
  & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),&
  & YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
  & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
  & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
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
    & YGP5%PRESF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QN(:,:,IH),YGP5%U0(:,IH),YGP5%V0(:,IH),&
    & YGP5%CPTGZ(:,IH),YGP5%CPTS(:,IH),YGP5%APHI(:,:,IH),YGP5%ES(:,:,IH),YGP5%RI(:,IH),YGP5%BN(:,IH),YGP5%BM(:,IH),YGP5%BH(:,IH),2,ZUV10M5)



! Load arrays into odb
CALL AEOLUS_GETAMD(YGP5%TF(:,:,IH), &
  &                YGP5%PRESH(:,:,IH), YGP5%GEOPH(:,:,IH), &
  &                YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,:,IH), &
  &                YGP5%UF(:,:,IH),    YGP5%VF(:,:,IH)   , &
  &                YGP5%QF(:,:,IH),    YGP5%CLWF(:,:,IH) , YGP5%CIWF(:,:,IH), YGP5%CCF(:,:,IH), &
  &                ZRHF5,   ZUV10M5,                &
  &                ILEN,    KDLEN                   &
  &                 )

!*         14.2    Say good-bye to ODB

CALL PUTDB('HRETR_AEOLUS', NUPTRA, IRET, INFO, 0,ZINFO,0)

CALL GOM_PLUS_DESTROY(YGP5)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HRETR_AEOLUS',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HRETR_AEOLUS
