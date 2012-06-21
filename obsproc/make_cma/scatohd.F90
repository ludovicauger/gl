SUBROUTINE SCATOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,&
                   &KHEADER ,PHEADER ,KHEADERL,&
                   &KINSPEC ,KREVENT2,&
                   &PSATRACK,KCELLNO ,KPROFL           )

!**** SUBROUTINE SCATOHD - FILL UP CMA'S SCAT. REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA SCAT. REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL SCATOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                     KHEADER ,PHEADER ,KHEADERL,
!                     KINSPEC ,KREVENT2,
!                     PSATRACK,KCELLNO ,KPROFL           )
!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION
!           PSATRACK= SATELLITE TRACK
!           KCELLNO = CELL NO.
!           KPROFL  = PRODUCT FLAG

!        SCATOHD IS CALLED BY SUBROUTINE SCATSIN

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2  ,NCMSCSAT ,&
            &NCMSCCNO ,NCMSCPFL
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KCDSQNO
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KCELLNO
INTEGER(KIND=JPIM) :: KHEADERL
INTEGER(KIND=JPIM) :: KINSPEC
INTEGER(KIND=JPIM) :: KOBSQNO
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KPROFL
INTEGER(KIND=JPIM) :: KREVENT2

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PSATRACK

REAL(KIND=JPRB) ::PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ICELNO, IINSWR, IOFF, IPRFL, IREV2WR, ISATTR, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SCAT. OBSERVATION HEADER (OPTIONAL PART)
!                       ----------------------------------------

IOFF =  NCMFHL

!*          1.1         INSTRUMENT SPECIFICATION

IINSWR          = IOFF + NCMINS(KCDSQNO,KOBSQNO)
KHEADER(IINSWR) = KINSPEC

!*          1.2         REPORT's EVENTS 2

IREV2WR         = IOFF + NCMREV2(KCDSQNO,KOBSQNO)
KHEADER(IREV2WR)= KREVENT2

!*          1.3         SATELLITE TRACK

ISATTR          = IOFF + NCMSCSAT
PHEADER(ISATTR) = PSATRACK

!*          1.4         CELL NO.

ICELNO          = IOFF + NCMSCCNO
KHEADER(ICELNO) = KCELLNO

!*          1.5         PRODUCT FLAG

IPRFL           = IOFF + NCMSCPFL
KHEADER(IPRFL ) = KPROFL
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE SCATOHD
