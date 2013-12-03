SUBROUTINE PREINTRAD(KDLEN,KHORIZ,KLEN,KSET,PTS,PWS,PSN,PU10N,PV10N,YDGOM)

!****  PREINTRAD  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        PREINTRAD PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTRAD(KDLEN,KLEN,KSET,PTS,PWS,PSN)

!        Where KDLEN   = First dimension (observations)
!              KLEN    = Actual number of observations
!              KSET    = Number (numero) of the obs set to be treated
!              PTS    = Surface skin temperature
!              PWS    = Soil wetness
!              PSN    = Snow depth
!              PU10N  = U-COMP OF 10M NEUTRAL WIND
!              PV10N  = V-COMP OF 10M NEUTRAL WIND


!        PREINTRAD IS CALLED FROM HOPAD

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     E.Andersson 990104 : Original
!     J.Hague:    21-Mar-2011: YDGOM Derived type added
!     A.Geer      13-Jun-2011 added 10m wind
!     J.Hague     28-May-2012  New GOMs
!     A. Geer     09-Jul-2012 Reintroduce multipoint ("2D") GOMs
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE GOM_MOD   ,ONLY : TYPE_GOM, GOM_SET, GID
USE YOMDB

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWS(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSN(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU10N(KDLEN,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV10N(KDLEN,KHORIZ) 
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPOSM,ILEN,JOBS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL :: LLSET

!     ------------------------------------------------------------------

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTRAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------
ILEN     = KLEN

DO JOBS = 1,ILEN
  IPOSM   = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)

  LLSET = GOM_SET(YDGOM, IPOSM, GID%RR_T, PTS(JOBS,:), LDSUM=.TRUE.)

  LLSET = GOM_SET(YDGOM, IPOSM, GID%SB_Q, PWS(JOBS,:)/1000._JPRB, LDSUM=.TRUE.)
  IF( .NOT. LLSET) THEN
    LLSET = GOM_SET(YDGOM, IPOSM, GID%RR_W, PWS(JOBS,:)/1000._JPRB, LDSUM=.TRUE.)
  ENDIF

  LLSET = GOM_SET(YDGOM, IPOSM, GID%SG_F   , PSN(JOBS,:)/1000._JPRB, LDSUM=.TRUE.)
  LLSET = GOM_SET(YDGOM, IPOSM, GID%VD_10NU, PU10N(JOBS,:)         , LDSUM=.TRUE.)
  LLSET = GOM_SET(YDGOM, IPOSM, GID%VD_10NV, PV10N(JOBS,:)         , LDSUM=.TRUE.)

  PTS(JOBS,:) = 0.0_JPRB
  PWS(JOBS,:) = 0.0_JPRB
  PSN(JOBS,:) = 0.0_JPRB
  PU10N(JOBS,:) = 0.0_JPRB
  PV10N(JOBS,:) = 0.0_JPRB
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTRAD',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PREINTRAD
