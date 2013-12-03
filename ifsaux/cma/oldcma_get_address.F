      SUBROUTINE oldCMA_GET_ADDRESS(kunit,kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
      implicit none
      INTEGER(KIND=JPIM), intent(in) :: kunit
      INTEGER(KIND=JPIM), intent(out):: kret
!     Sami Saarinen, ECMWF, 12/11/97 : gradually becomes obsolete
! === END OF INTERFACE BLOCK ===
      INTEGER(KIND=JPIM) :: iret_pbio
      INTEGER(KIND=JPIM) :: nobytes
      REAL(KIND=JPRB) :: zitem

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDCMA_GET_ADDRESS',0,ZHOOK_HANDLE)
      inquire(iolength=nobytes) zitem
      if (nobytes /= 8) then
         kret = -3
         IF (LHOOK) CALL DR_HOOK('OLDCMA_GET_ADDRESS',1,ZHOOK_HANDLE)
         return
      endif

      call PBSEEK(kunit, 0, 1, iret_pbio) ! Get current position in bytes

      if (iret_pbio >= 0) then
         if (mod(iret_pbio,nobytes) == 0) then ! Check against word bdry
            kret = iret_pbio/nobytes
         else
            kret = -4
         endif
      else
         kret = iret_pbio
      endif

      IF (LHOOK) CALL DR_HOOK('OLDCMA_GET_ADDRESS',1,ZHOOK_HANDLE)
      END SUBROUTINE oldCMA_GET_ADDRESS
