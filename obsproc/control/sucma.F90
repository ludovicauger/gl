SUBROUTINE SUCMA(LDINCREM,LDCANARI,KMDI)

!**** SUBROUTINE SUCMA - SETUP CMA FORMAT

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        CMA FORMAT SETUP

!**   INTERFACE
!     ---------

!        CALL SUCMA(LDINCREM,LDCANARI,KMDI)
!     WHERE:
!           LDINCREM = INCREMENTAL SWITCH
!           LDCANARI = CANARI (FRENCH OI) SWITCH
!           KMDI     = MISSING IND.

!        SUCMA IS CALLED BY

!**   METHOD
!     ------

!        CMA RELEVANT PARAMETERS/FORMATS/ARRAYS ARE DEFINED.

!**   EXTERNALS
!     ---------

!        SUCMAF   - NEW CMA FORMAT

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------

!*

!        1.             CMA DEFINITION
!                       --------------


!*          1.1         NEW CMA FORMAT


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KMDI

!     DUMMY LOGICAL SCALARS
LOGICAL LDCANARI
LOGICAL LDINCREM

CALL SUCMAF(LDINCREM,LDCANARI,KMDI)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE SUCMA



