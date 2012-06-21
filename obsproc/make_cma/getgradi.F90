SUBROUTINE GETGRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,&
                   &KFLPOS,KSDPOS,KSBPOS,&
                   &KN,PVALUES,KDIM1,KDIM2,&
                   &LDQC,LDSD,LDBIAS,KOFFSET,&
                   &PRADI,KCLEAR,PCLEAR,KRADFLG,PSD,LDBIASCVT)

!**** SUBROUTINE GETGRADI - GET RADIANCE, SD AND ITS FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET RADIANCE, STANDARD DEVIATION AND ITS FLAG BUFR REPORT

!**   INTERFACE
!     ---------

!        CALL GETGRADI(KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KFLPOS,KSDPOS,KSBPOS,
!                     KN,PVALUES,KDIM1,KDIM2,
!                     LDQC,LDSD,LDBIAS,KOFFSET,
!                     PRADI,KCLEAR,PCLEAR,KRADFLG,PSD,LDBIASCVT)
!     WHERE:
!            KBOBTYP   = BUFR OBS. TYPE
!            KBCDTYP   = BUFR CODE TYPE
!            KBOTSQNO  = BUFR OBS. TYPE SQ. NO.
!            KFLPOS    = FLAG POS. ARRAY
!            KSDPOS    = SDPOS. ARRAY
!            KSBPOS    = SUB. VALUES POS. ARRAY
!            KN        = BUFR REPORT SQ. NO.  
!            KBCDSQNO  = BUFR CODE TYPE SQ. NO.
!            PVALUES   = EXPANDED VALUES
!            KDIM1     = DIMENSION 1
!            KDIM2     = DIMENSION 2
!            LDQC      = QC INDICATOR
!            LDSD      = SD INDICATOR
!            LDBIAS    = BIAS CORRECTION INDICATOR
!            KOFFSET   = LOOKUP TABLE OFFSET
!            PRADI     = RADIANCE
!            KCLEAR    = POSITION OF PERCENT CLEAR INFORMATION
!            PCLEAR    = PERCENTAGE OF CLEAR PIXELS IN CSR
!            KRADFLG   = RADIANCE FLAG
!            PSD       = STANDARD DEVIATION
!            LDBIASCVT = BIAS CORRECTED VALUE TAKEN

!        GETGRADI IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE OBSERVED RADIANCE AND ITS FLAG AND SD ARE FOUND FROM BUFR REPORT.

!     EXTERNALS
!     ---------

!        ENDRUN     - ABORT
!        GETVLFLSD  - GET VALUE/FLAG

!     MODIFICATIONS
!     -------------
!     28/8/2001 Christina Koepken : introduction of percent clear info extraction

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBRADPOS
USE YOMBOCTP , ONLY : NBOTSATO,NBSOST89
USE YOMNUMC  , ONLY : NMDI      ,RADIANS  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,RMDI     ,EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDSQNO
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KBOTSQNO
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KOFFSET
INTEGER(KIND=JPIM) :: KCLEAR
INTEGER(KIND=JPIM) :: KRADFLG

!     DUMMY LOGICAL SCALARS
LOGICAL LDQC
LOGICAL LDSD
LOGICAL LDBIAS
LOGICAL LDBIASCVT


!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PRADI,PCLEAR,PSD
REAL(KIND=JPRB) :: PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: KFLPOS(KDIM1,KDIM2),KSDPOS(KDIM1,KDIM2),KSBPOS (KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IRAD, IRADFLG, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG, ZRADI, ZSD, ZCLEAR

!-----------------------------------------------------------------------

#include "stmfun.h"

!*
!        0.             PRESET
!                       ------

IRAD   =  NBRADPOS(KBCDSQNO,KBOTSQNO)
IF(IRAD  /= NMDI)       THEN
  IRAD    = IRAD  + KOFFSET
ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRADI'')')
  WRITE(NOUT,'('' RADIANCE POS. NOT DEFINED'')')
  WRITE(NOUT,'('' BUFR OBS. TYPE:'',I10)') KBOBTYP
  WRITE(NOUT,'('' BUFR SUBTYPE  :'',I10)') KBCDTYP
  CALL ABOR1('SUBROUTINE GETGRADI')
ENDIF

ZRADI   = RMDI
ZCLEAR  = RMDI
ZSD     = RMDI
IRADFLG = 0

!-----------------------------------------------------------------------
!*
!        1.             SATOBS
!                       ------

IF(KBOBTYP == NBOTSATO)               THEN
  IF(KBCDTYP == NBSOST89)                   THEN

!*          1.1         RADIANCE

    CALL GETVLFLSD(KFLPOS,KSDPOS,KSBPOS,&
     &KN,PVALUES,KDIM1,KDIM2,&
     &LDQC,LDSD,LDBIAS,IRAD,&
     &ZRADI,KCLEAR,ZCLEAR,IRADFLG,ZSD,LDBIASCVT)

    PRADI   = ZRADI
    PCLEAR  = ZCLEAR
    KRADFLG = IRADFLG
    PSD     = ZSD

  ENDIF
!*
!-----------------------------------------------------------------------

!        9.             UNKNOWN BUFR OBS. TYPE
!                       ----------------------

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETRADI'')')
  WRITE(NOUT,'('' UNKNOWN BUFR OBS. TYPE:'',I10)') KBOBTYP
  CALL ABOR1('SUBROUTINE GETGRADI')
ENDIF
!*
!-----------------------------------------------------------------------

!        10.            RETURN
!                       ------

RETURN
END SUBROUTINE GETGRADI
