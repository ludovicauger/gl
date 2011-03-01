      SUBROUTINE GRIB_REWIND(kunit, kret)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

c
c***  SUBROUTINE GRIB_REWIND(kunit, kret)
c
c     Sami Saarinen, ECMWF, 27/11/95
c
c***  Purpose:
c
c     To rewind the GRIB file
c
c***  Externals:
c
c     PBSEEK    - Repositions file to the beginning
c
c***  Notes:
c
c     Coded in Fortran-90
c
c*** Input variables
      integer, intent(in) :: kunit ! PBIO file pointer
c*** Output variables
      integer, intent(out):: kret  ! Return code
                                   !  0 = OK
                                   ! -1 = File handling error
c-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===
      
      integer iret_pbio

c
c     1. Rewind the file to the beginning and set the return code
c        --------------------------------------------------------
c

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('GRIB_REWIND',0,ZHOOK_HANDLE)
      call PBSEEK(kunit, 0, 0, iret_pbio)

      if (iret_pbio /= 0) then
         kret = -1
      else
         kret = 0
      endif

      IF (LHOOK) CALL DR_HOOK('GRIB_REWIND',1,ZHOOK_HANDLE)
      END
