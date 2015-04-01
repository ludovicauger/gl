SUBROUTINE PREINTR(KDLEN,KHORIZ,KLEN,KSET,PLS5,PCI5,PAL5,PTS5,PWS5,PSN5,PU10N5,PV10N5,YDGOM)

!****  PREINTR  - SURFACE QUANTITIES INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        PREINTR PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTR(...)

!        Where KDLEN   = First dimension (observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
!              PLS5    = Land/Sea Mask
!              PCI5    = Sea-ice fraction
!              PAL5    = Albedo
!              PTS5    = Surface skin temperature
!              PWS5    = Soil wetness
!              PSN5    = Snow depth
!              PU10N5  = U-COMP OF 10M NEUTRAL WIND
!              PV10N5  = V-COMP OF 10M NEUTRAL WIND
!

!        PREINTR IS CALLED FROM HOP

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     C.Payan     0505?? : *GOMEC%ECCI controlled by NUSE_ECCI key
!     A.Geer      110323 : Now generic, not just radiances
!     J.Hague:    21-Mar-2011 YDGOM Derived type added
!     A.Geer      13-Jun-2011 gom/gom5 cleaned
!     A.Geer      13-Jan-2012 added 10m neutral wind
!     A.Geer      13-Jun-2012 GOM rewrite
!     A. Geer     10-Jul-2012 : GOM multipoint ("2D") reintroduced
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMOBSET , ONLY : MTYPOB
USE YOMCT0   , ONLY : LECMWF
USE YOMDB
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_GET, GID
USE YOEPHY   , ONLY : YREPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLS5(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCI5(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAL5(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWS5(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSN5(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU10N5(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV10N5(KDLEN,KHORIZ) 
TYPE(TYPE_GOM) ,INTENT(IN) :: YDGOM

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IOBSTYPE,IPOSM,ILEN,JOBS
REAL(KIND=JPRB) :: ZRTFREEZSICE
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZHUGE
LOGICAL :: LLGOT

!     ------------------------------------------------------------------

#include "surf_inq.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------

CALL SURF_INQ(YREPHY%YSURF,PRTFREEZSICE=ZRTFREEZSICE)
ILEN     = KLEN
IOBSTYPE = MOD(MTYPOB(KSET),100)

ZHUGE = -HUGE(ZHUGE)

DO JOBS = 1,ILEN

  IPOSM   = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%RR_T, PTS5(JOBS,:))

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%SB_Q, PWS5(JOBS,:))
  IF(.NOT.LLGOT) THEN
    LLGOT = GOM_GET(YDGOM, IPOSM, GID%RR_W, PWS5(JOBS,:))
  ENDIF
  PWS5(JOBS,:) = PWS5(JOBS,:)/1000._JPRB

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%SG_F, PSN5(JOBS,:))
  PSN5(JOBS,:) = PSN5(JOBS,:)/1000._JPRB

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%VD_10NU, PU10N5(JOBS,:))
  LLGOT = GOM_GET(YDGOM, IPOSM, GID%VD_10NV, PV10N5(JOBS,:))
  LLGOT = GOM_GET(YDGOM, IPOSM, GID%VF_LSM,  PLS5 (JOBS,:))
  LLGOT = GOM_GET(YDGOM, IPOSM, GID%VF_ALBF, PAL5 (JOBS,:))
  IF (LECMWF) THEN
    LLGOT = GOM_GET(YDGOM, IPOSM, GID%VF_CI, PCI5 (JOBS,:))
  ELSE
    PCI5(JOBS,:)=0.0_JPRB
    WHERE(PTS5(JOBS,:) < ZRTFREEZSICE) PCI5(JOBS,:) = 1._JPRB - PLS5(JOBS,:)
  ENDIF
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTR',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PREINTR
