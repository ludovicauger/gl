SUBROUTINE SATAMOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,&
                    &KHEADER ,PHEADER ,KHEADERL,&
                    &KINSPEC ,KREVENT2,&
                    &PCLMCM  ,PIDUIP  ,PDPTU   ,&
                    &PAMQI1  ,PAMQI2  ,PAMQI3  , PTEMP   )

!**** SUBROUTINE SATAMOHD - FILL UP CMA'S SATOB REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA SATAM REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL SATAMOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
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
!           PDPTU   = DATA PROC. TECHNIQUE USED FOR QUALITY INDICATOR
!           PAMQI1  = QUALITY INDICATOR 1
!           PAMQI2  = QUALITY INDICATOR 2
!           PAMQI3  = QUALITY INDICATOR 3
!           PTEMP   = COLDEST CLUSTER BRIGHTNESS TEMPERATURE

!        SATAMOHD IS CALLED BY SUBROUTINE SATAMIN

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
            &NCMSBIUP ,NCMSBDPT ,NCMSBQI1 ,NCMSBQI2 ,NCMSBQI3, &
            &NCM_TB_AT_SATOB
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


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
REAL(KIND=JPRB) :: PAMQI1
REAL(KIND=JPRB) :: PAMQI2
REAL(KIND=JPRB) :: PAMQI3
REAL(KIND=JPRB) :: PTEMP
REAL(KIND=JPRB) :: PDPTU
REAL(KIND=JPRB) :: PCLMCM
REAL(KIND=JPRB) :: PIDUIP

REAL(KIND=JPRB) ::PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ICMSBCMM, ICMSBIUP, ICMSBQI1, ICMSBQI2, ICMSBQI3,ICM_tb_AT_satob,&
             &ICMSBDPT, IINSWR, IOFF, IREV2WR, KBP, KVAL, &
             &KVAR, ICM_TB_AT_SATOB

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SATAM OBSERVATION HEADER (OPTIONAL PART)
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

!*          1.5         DATA PROC. TECHNIQUE USED FOR QUALITY INDICATOR

ICMSBDPT         = IOFF + NCMSBDPT
PHEADER(ICMSBDPT)= PDPTU

!*          1.6         QUALITY INDICATOR 1

ICMSBQI1         = IOFF + NCMSBQI1
PHEADER(ICMSBQI1)= PAMQI1

!*          1.7         QUALITY INDICATOR 2

ICMSBQI2         = IOFF + NCMSBQI2
PHEADER(ICMSBQI2)= PAMQI2

!*          1.8         QUALITY INDICATOR 3

ICMSBQI3         = IOFF + NCMSBQI3
PHEADER(ICMSBQI3)= PAMQI3

!*          1.9         COLDEST CLUSTER TEMPERATURE

ICM_tb_AT_satob  = IOFF + NCM_tb_AT_satob
PHEADER(ICM_tb_AT_satob)= PTEMP

!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE SATAMOHD
