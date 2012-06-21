SUBROUTINE SUCMAF(LDINCREM,LDCANARI,KMDI)

!**** SUBROUTINE SUCMAF - CENTRAL MEMORY ARRAY FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET CMA FORMAT

!**   INTERFACE
!     ---------

!        CALL SUCMAF(LDINCREM,LDCANARI,KMDI)
!     WHERE:
!           LDINCREM = INCREMENTAL SWITCH
!           LDCANARI = CANARI NFRENCH OI) SWITCH
!           KMDI     = MISSING IND.

!        SUCMAF IS CALLED BY

!**   METHOD
!     ------

!        CMA FORMAT IS SET.

!**   EXTERNALS
!     ---------

!       SUCMAD1  - FIRST DDR FORMAT
!       SUCMAD2  - SECOND DDR FORMAT
!       SUCMAHF  - FIXED HEADER PART FORMAT
!       SUCMAHO  - OPTIONAL HEADER PART FORMAT
!       SUCMABDF - FIXED BODY ENTRY PART FORMAT
!       SUCMABRD - OPTIONAL (RUN DEPENDENT) BODY ENTRY FORMAT
!       SUCMABTD - OPTIONAL (OBS./CODE TYPE DEPENDENT) BODY ENTRY FORMAT

!**   MODIFICATION
!     ------------

!-----------------------------------------------------------------------



!*

!        1.       CMA DDR FORMAT
!                 --------------


!*          1.1   FIRST CMA DDR


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KMDI

!     DUMMY LOGICAL SCALARS
LOGICAL LDCANARI
LOGICAL LDINCREM

CALL SUCMAD1

!*          1.2   SECOND CMA DDR

CALL SUCMAD2
!*
!-----------------------------------------------------------------------

!        2.        CMA HEADER FORMAT
!                  -----------------


!*          2.1    FIXED PART

CALL SUCMAHF

!*          2.2    OPTIONAL (OBS./CODE TYPE DEPENDENT)

CALL SUCMAHO(LDINCREM,LDCANARI,KMDI)
!*
!-----------------------------------------------------------------------

!        3.        CMA BODY ENTRY FORMAT
!                  ---------------------


!*          3.1    FIXED PART

CALL SUCMABDF

!*          3.2    OPTIONAL PART (RUN DEPENDENT)

CALL SUCMABRD(LDINCREM,LDCANARI)

!*          3.3    OPTIONAL PART (OBS./CODE TYPE DEPENDENT)

CALL SUCMABTD
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

RETURN
END SUBROUTINE SUCMAF
