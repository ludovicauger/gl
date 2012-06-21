SUBROUTINE CHECKIO(KUNIT,KUNITS)

!**** SUBROUTINE CHECKIO - I/O STATUS

!        D. VASILJEVIC   ECMWF     03/10/94

!     PURPOSE
!     -------

!        GET IO STATUS FOR UNIT KUNIT

!     INTERFACE
!     ---------

!        CALL CHECKIO(KUNIT,KUNITS)

!     WHERE:
!            KUNIT = I/O DEVICE NUMBER
!            KUNITS= UNIT STATUS

!     METHOD
!     ------

!        TEST FOR I/O COMPLETION. IF AN ERROR CONDITION IS DETECTED,
!     TERMINATE EXECUTION WITH A SUITABLE MESSAGE.

!     EXTERNALS
!     ---------

!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------




!*       1.       TEST FOR I/O COMPLETION
!                 -----------------------

#ifdef CRAY

!*          1.1   UNIT STATUS


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KUNIT
INTEGER(KIND=JPIM) :: KUNITS

KUNITS = UNIT(KUNIT)
!     IU     = UNIT(KUNIT)
!     IF(IU.LT.0)                                   GO TO 2

!*          1.2   I/O ERROR

!120  CONTINUE
!     WRITE(NOUT,9901)
!     WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') KUNIT
!     IF(IU.EQ.0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
!     WRITE(NOUT,9901)

!     CALL ENDRUN
#endif
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
RETURN
9901 FORMAT('1**********************')
END SUBROUTINE CHECKIO
