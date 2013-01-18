SUBROUTINE PREINTR(KDLEN,KLEN,KSET,PLS5,PCI5,PAL5,PTS5,PWS5,PSN5,YDGOM)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMOBSET , ONLY : MTYPOB
USE YOMDB
USE GOMS_MIX , ONLY : TYPE_GOMALL

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCI5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAL5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSN5(KDLEN) 
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IOBSTYPE,IPOSM,ILEN,JOBS
REAL(KIND=JPRB) :: ZRTFREEZSICE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "surf_inq.h"
END INTERFACE

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------

CALL SURF_INQ(PRTFREEZSICE=ZRTFREEZSICE)
ILEN     = KLEN
IOBSTYPE = MOD(MTYPOB(KSET),100)

DO JOBS = 1,ILEN
  IPOSM   = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
    PTS5(JOBS) = YDGOM%YS(IPOSM)%TS
    PWS5(JOBS) = YDGOM%YS(IPOSM)%WS/1000._JPRB
    PSN5(JOBS) = YDGOM%YS(IPOSM)%SN/1000._JPRB
  PLS5(JOBS) = YDGOM%YEC(IPOSM)%ECLSMA
  PAL5(JOBS) = YDGOM%YEC(IPOSM)%ECALBE
  IF (YDGOM%NUSE_ECCI == 1) THEN
    PCI5(JOBS)=YDGOM%YEC(IPOSM)%ECCI
  ELSE
    IF (PTS5(JOBS) < ZRTFREEZSICE) THEN
      PCI5(JOBS)=1.
    ELSE
      PCI5(JOBS)=0.
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTR',1,ZHOOK_HANDLE)
END SUBROUTINE PREINTR
