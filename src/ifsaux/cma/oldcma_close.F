      SUBROUTINE OLDCMA_CLOSE(KUNIT, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

!
!***  SUBROUTINE oldCMA_CLOSE(kunit, kret)
!
!     Sami Saarinen, ECMWF, 19/8/95
!     Sami Saarinen, ECMWF, 12/11/97 : gradually becomes obsolete
!
!***  Purpose:
!
!     Close the Comprehensive Memory Array (CMA) file
!
!***  Externals:
!
!     PBCLOSE    - Closes the Comprehensive Memory Array (CMA) file
!
!***  Notes:
!
!     Coded in Fortran-90
!
!***  Input variables
      INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! PBIO file pointer
!*** Output variables
      INTEGER(KIND=JPIM), INTENT(OUT):: KRET  ! Return code
                                   !  0 = OK
                                   ! -1 = File handling error
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDCMA_CLOSE',0,ZHOOK_HANDLE)
      CALL PBCLOSE(KUNIT, KRET)

      IF (LHOOK) CALL DR_HOOK('OLDCMA_CLOSE',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDCMA_CLOSE
