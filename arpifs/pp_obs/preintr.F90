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

#include "tsmbkind.h"

USE YOMMVO   , ONLY : GSCTS5   ,GSCTS    ,&
           &GSSTS5   ,GSSWS5   ,GSSSN5   ,GSSTS    ,GSSWS    ,GSSSN,&
           &GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSTS    ,GOSWS    ,GOSSN
USE YOMCT0B  , ONLY : LECMWF
USE YOMOBA   , ONLY : MAPOMM
USE YOMOBSET , ONLY : MTYPOB
USE YOMCTOBS , ONLY : ECLSMA   ,ECCI     ,ECALBE
USE YOMCOCTP , ONLY : NSCATT   ,NSATEM
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL
USE YOESOIL  , ONLY : RTFREEZSICE
USE YOMDB    , ONLY : MOBHDR, MDB_abnob_AT_index

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KSET,KDLEN,KLEN
REAL_B, INTENT(OUT), DIMENSION(KDLEN) :: PLS5,PCI5,PAL5,PTS5,PWS5,PSN5

INTEGER_M :: IOBSTYPE,IABNOB,IPOSM,ILEN,JOBS

!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------
ILEN     = KLEN
IOBSTYPE = MOD(MTYPOB(KSET),100)

DO JOBS = 1,ILEN
  IABNOB  = MOBHDR(JOBS,MDB_abnob_AT_index)
  IPOSM   = MAPOMM(IABNOB)
  IF(IOBSTYPE.EQ.NSATEM) THEN
    IF(LTLINT .AND. LOBSTL) THEN
      PTS5(JOBS) = GSSTS5(IPOSM)
      PWS5(JOBS) = GSSWS5(IPOSM)/1000._JPRB
      PSN5(JOBS) = GSSSN5(IPOSM)/1000._JPRB
    ELSE
      PTS5(JOBS) = GSSTS (IPOSM)
      PWS5(JOBS) = GSSWS (IPOSM)/1000._JPRB
      PSN5(JOBS) = GSSSN (IPOSM)/1000._JPRB
    ENDIF
  ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
    IF(LTLINT .AND. LOBSTL) THEN
      PTS5(JOBS) = GSCTS5(IPOSM)
    ELSE
      PTS5(JOBS) = GSCTS (IPOSM)
    ENDIF
    PWS5(JOBS) = _ZERO_
    PSN5(JOBS) = _ZERO_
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

RETURN
END SUBROUTINE PREINTR
