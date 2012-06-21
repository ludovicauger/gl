SUBROUTINE GETHEADL(KOBTYP ,KCDTYP ,KOTSQNO ,KCDSQNO,&
                    &KHEADFL,KHEADOL,KHEADERL         )

!**** SUBROUTINE GETHEADL - CMA REPORT HEADER LENGTHS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        DEFINE CMA REPORT HEADER LENGTHS

!**   INTERFACE
!     ---------

!        CALL GETHEADL(KOBTYP,KCDTYP,KHEADFL,KHEADOL)
!     WHERE:
!           KOBTYP  = OBSERVATION TYPE
!           KCDTYP  = OBSERVATION CODE TYPE
!           KHEADFL = OBSERVATION HEADER FIXED LEN.
!           KHEADOL = OBSERVATION HEADER OPTIONAL LEN.

!        GETHEADL IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        REPORT'S HEADER LENGTH IS WORKED OUT.

!     EXTERNALS
!     ---------

!        ENDRUN - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMHDR , ONLY : NCMFHL   ,NCMOHL

!*

!        1.             CMA REPORT HEADER LEN.
!                       ----------------------


!*          1.1         FIXED LENGTH


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KCDSQNO
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KHEADERL
INTEGER(KIND=JPIM) :: KHEADFL
INTEGER(KIND=JPIM) :: KHEADOL
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KOTSQNO

KHEADFL = NCMFHL

!*          1.2         OPTIONAL LENGTH (TAKE IT FROM LOOKUP TABLE)

KHEADOL = NCMOHL(KCDSQNO,KOTSQNO)

!*          1.3         TOTAL LENGTH

KHEADERL= KHEADFL + KHEADOL
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE GETHEADL
