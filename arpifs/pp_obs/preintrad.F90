SUBROUTINE PREINTRAD(KDLEN,KLEN,KSET,PTS,PWS,PSN)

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

!        PREINTRAD IS CALLED FROM HOPAD

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     E.Andersson 990104 : Original
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMVO   , ONLY : GSCTS    ,GSSTS    ,GSSWS    ,GSSSN,&
           &GOSTS    ,GOSWS    ,GOSSN
USE YOMOBA   , ONLY : MAPOMM
USE YOMOBSET , ONLY : MTYPOB
USE YOMCTOBS , ONLY : ECLSMA   ,ECVEGE   ,ECALBE
USE YOMCOCTP , ONLY : NSCATT   ,NSATEM
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL
USE YOMDB    , ONLY : MOBHDR, MDB_abnob_AT_index

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KSET,KDLEN,KLEN
REAL_B, INTENT(INOUT), DIMENSION(KDLEN) :: PTS,PWS,PSN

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
    GSSTS (IPOSM) = GSSTS (IPOSM) + PTS(JOBS)
    GSSWS (IPOSM) = GSSWS (IPOSM) + PWS(JOBS)/1000._JPRB
    GSSSN (IPOSM) = GSSSN (IPOSM) + PSN(JOBS)/1000._JPRB
  ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
    GSCTS (IPOSM) = GSCTS (IPOSM) + PTS(JOBS)
  ELSE
    GOSTS (IPOSM) = GOSTS (IPOSM) + PTS(JOBS)
    GOSWS (IPOSM) = GOSWS (IPOSM) + PWS(JOBS)/1000._JPRB
    GOSSN (IPOSM) = GOSSN (IPOSM) + PSN(JOBS)/1000._JPRB
  ENDIF
  PTS(JOBS) = _ZERO_
  PWS(JOBS) = _ZERO_
  PSN(JOBS) = _ZERO_
ENDDO

!*
!     ------------------------------------------------------------------

!        9.       RETURN
!                 ------

RETURN
END SUBROUTINE PREINTRAD
