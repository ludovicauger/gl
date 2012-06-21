SUBROUTINE PREINTR(KDLEN,KLEN,KSET,PLS5,PCI5,PAL5,PTS5,PWS5,PSN5)

!****  PREINTR  - PREPARATION FOR THE RADIANCE INTERPOLATION

!     ERIK ANDERSSON          01/04/99       ECMWF

!     PURPOSE
!     -------

!        PREINTR PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTR(KDLEN,KLEN,KSET,PLS5,PCI5,PAL5,PTS5,PWS5,PSN5)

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
!     E.Andersson 990104 : Original
!     P.Viterbo   990901 : Sea-ice fraction
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMVO   , ONLY : GSCTS5   ,GSCTS    ,&
 & GSSTS5   ,GSSWS5   ,GSSSN5   ,GSSTS    ,GSSWS    ,GSSSN,&
 & GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSTS    ,GOSWS    ,GOSSN  
USE YOMCT0B  , ONLY : LECMWF
USE YOMOBSET , ONLY : MTYPOB
USE YOMCTOBS , ONLY : ECLSMA   ,ECCI     ,ECALBE
USE YOMCOCTP , ONLY : NSCATT   ,NSATEM
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL
USE YOESOIL  , ONLY : RTFREEZSICE
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KDLEN ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCI5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAL5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSN5(KDLEN) 
INTEGER(KIND=JPIM) :: IOBSTYPE,IABNOB,IPOSM,ILEN,JOBS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------
IF (LHOOK) CALL DR_HOOK('PREINTR',0,ZHOOK_HANDLE)
ILEN     = KLEN
IOBSTYPE = MOD(MTYPOB(KSET),100)

DO JOBS = 1,ILEN
  IABNOB  = MOBHDR(JOBS,MDB_ABNOB_AT_INDEX)
  IPOSM   = MOBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
  IF(IOBSTYPE == NSATEM) THEN
    IF(LTLINT .AND. LOBSTL) THEN
      PTS5(JOBS) = GSSTS5(IPOSM)
      PWS5(JOBS) = GSSWS5(IPOSM)/1000._JPRB
      PSN5(JOBS) = GSSSN5(IPOSM)/1000._JPRB
    ELSE
      PTS5(JOBS) = GSSTS (IPOSM)
      PWS5(JOBS) = GSSWS (IPOSM)/1000._JPRB
      PSN5(JOBS) = GSSSN (IPOSM)/1000._JPRB
    ENDIF
  ELSEIF(IOBSTYPE == NSCATT) THEN
    IF(LTLINT .AND. LOBSTL) THEN
      PTS5(JOBS) = GSCTS5(IPOSM)
    ELSE
      PTS5(JOBS) = GSCTS (IPOSM)
    ENDIF
    PWS5(JOBS) = 0.0_JPRB
    PSN5(JOBS) = 0.0_JPRB
  ELSE
    IF(LTLINT .AND. LOBSTL) THEN
      PTS5(JOBS) = GOSTS5(IPOSM)
      PWS5(JOBS) = GOSWS5(IPOSM)/1000._JPRB
      PSN5(JOBS) = GOSSN5(IPOSM)/1000._JPRB
    ELSE
      PTS5(JOBS) = GOSTS (IPOSM)
      PWS5(JOBS) = GOSWS (IPOSM)/1000._JPRB
      PSN5(JOBS) = GOSSN (IPOSM)/1000._JPRB
    ENDIF
  ENDIF
  PLS5(JOBS) = ECLSMA(IABNOB)
  PAL5(JOBS) = ECALBE(IABNOB)
  IF (LECMWF) THEN
    PCI5(JOBS)=ECCI(IABNOB)
  ELSE
    IF (PTS5(JOBS) < RTFREEZSICE) THEN
      PCI5(JOBS)=1.
    ELSE
      PCI5(JOBS)=0.
    ENDIF
  ENDIF
ENDDO

!*
!     ------------------------------------------------------------------

!        9.       RETURN
!                 ------

IF (LHOOK) CALL DR_HOOK('PREINTR',1,ZHOOK_HANDLE)
END SUBROUTINE PREINTR
