SUBROUTINE PREINTRTL(KDLEN,KHORIZ,KLEN,KSET,PTS,PWS,PSN,PU10N,PV10N,YDGOM)

!****  PREINTRTL  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        PREINTRTL PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTRTL(KDLEN,KLEN,KSET,PTS,PWS,PSN)

!        Where KDLEN   = First dimension (observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
!              PTS    = Surface skin temperature
!              PWS    = Soil wetness
!              PSN    = Snow depth
!              PU10N  = U-COMP OF 10M NEUTRAL WIND
!              PV10N  = V-COMP OF 10M NEUTRAL WIND

!        PREINTRTL IS CALLED FROM HOPTL

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     E.Andersson 990104 : Original
!     J.Hague     21-Mar-2011 YDGOM Derived type added
!     A.Geer      13-Jun-2011 Add 10m wind
!     J Hague     02-May-2012 Updated for new_gom 
!     A. Geer     10-Jul-2012 GOM multipoint ("2D") reintroduced
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE GOM_MOD   ,ONLY : TYPE_GOM, GID, GOM_GET
USE YOMOBSET , ONLY : MTYPOB
USE YOMDB

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTS(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWS(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSN(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU10N(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV10N(KDLEN,KHORIZ) 
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IOBSTYPE,IPOSM,ILEN,JOBS
LOGICAL :: LLGOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTRTL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------
ILEN     = KLEN
IOBSTYPE = MOD(MTYPOB(KSET),100)

DO JOBS = 1,ILEN
  IPOSM   = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%RR_T, PTS(JOBS,:), PSET_MISSING = 0.0_JPRB)

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%SB_Q, PWS(JOBS,:), PSET_MISSING = 0.0_JPRB)
  IF(.NOT.LLGOT) THEN
    LLGOT = GOM_GET(YDGOM, IPOSM, GID%RR_W, PWS(JOBS,:), PSET_MISSING = 0.0_JPRB)
  ENDIF
  PWS(JOBS,:) = PWS(JOBS,:)/1000._JPRB 

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%SG_F, PSN(JOBS,:), PSET_MISSING = 0.0_JPRB)
  PSN(JOBS,:) = PSN(JOBS,:)/1000._JPRB 

  LLGOT = GOM_GET(YDGOM, IPOSM, GID%VD_10NU, PU10N(JOBS,:), PSET_MISSING = 0.0_JPRB)
  LLGOT = GOM_GET(YDGOM, IPOSM, GID%VD_10NV, PV10N(JOBS,:), PSET_MISSING = 0.0_JPRB)

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTRTL',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PREINTRTL
