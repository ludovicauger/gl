SUBROUTINE SATOBOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,&
                    &KHEADER ,PHEADER ,KHEADERL,&
                    &KINSPEC ,KREVENT2,&
                    &PCLMCM  ,PIDUIP  ,PDPTU   ,PTEMP)

!**** SUBROUTINE SATOBOHD - FILL UP CMA'S SATOB REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA SATOB REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL SATOBOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                      KHEADER ,PHEADER ,KHEADERL,
!                      KINSPEC ,KREVENT2,
!                      PCLMCM  ,PIDUIP  ,PDPTU            )
!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION
!           PCLMCM  = CLOUD MOTION COMP. METHOD
!           PIDUIP  = INS. DATA USED IN PROC.
!           PDPTU   = DATA PROC. TECHNIQUE USED
!           PTEMP   = COLDEST CLUSTER BRIGHTNESS TEMPERATURE

!        SATOBOHD IS CALLED BY SUBROUTINE SATOBIN

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------
!     Niels Bormann   21/09/2001  Added coldest cluster brightness temperature
!
!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2  ,NCMSBCMM ,&
            &NCMSBIUP ,NCMSBDPT, NCM_TB_AT_SATOB
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KCDSQNO
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KHEADERL
INTEGER(KIND=JPIM) :: KINSPEC
INTEGER(KIND=JPIM) :: KOBSQNO
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KREVENT2

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PCLMCM
REAL(KIND=JPRB) :: PDPTU
REAL(KIND=JPRB) :: PIDUIP
REAL(KIND=JPRB) :: PTEMP

REAL(KIND=JPRB) ::PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ICMSBCMM, ICMSBDPT, ICMSBIUP, IINSWR, IOFF,&
             &IREV2WR, KBP, KVAL, KVAR, ICM_TB_AT_SATOB

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SATOB OBSERVATION HEADER (OPTIONAL PART)
!                       ----------------------------------------

IOFF =  NCMFHL

!*          1.1         INSTRUMENT SPECIFICATION

IINSWR           = IOFF + NCMINS(KCDSQNO,KOBSQNO)
KHEADER(IINSWR ) = KINSPEC

!*          1.2         REPORT's EVENTS 2

IREV2WR          = IOFF + NCMREV2(KCDSQNO,KOBSQNO)
KHEADER(IREV2WR )= KREVENT2

!*          1.3         CLOUD MOTION COMP. METHOD

ICMSBCMM         = IOFF + NCMSBCMM
PHEADER(ICMSBCMM)= PCLMCM

!*          1.4         INS. DATA USED IN PROC.

ICMSBIUP         = IOFF + NCMSBIUP
PHEADER(ICMSBIUP)= PIDUIP

!*          1.5         DATA PROC. TECHNIQUE USED

ICMSBDPT         = IOFF + NCMSBDPT
PHEADER(ICMSBDPT)= PDPTU

!*          1.6         COLDEST CLUSTER BRIGHTNESS TEMPERATURE

ICM_tb_AT_satob         = IOFF + NCM_tb_AT_satob
PHEADER(ICM_tb_AT_satob)= PTEMP

!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE SATOBOHD
