      SUBROUTINE oldCMA_SET_ADDRESS(kunit,kword_addr,kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
      implicit none
      INTEGER(KIND=JPIM), intent(in) :: kunit, kword_addr
      INTEGER(KIND=JPIM), intent(out):: kret
!     Sami Saarinen, ECMWF, 12/11/97 : gradually becomes obsolete
! === END OF INTERFACE BLOCK ===
      INTEGER(KIND=JPIM) :: iret_pbio
      INTEGER(KIND=JPIM) :: nobytes
      REAL(KIND=JPRB) :: zitem

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDCMA_SET_ADDRESS',0,ZHOOK_HANDLE)
      inquire(iolength=nobytes) zitem
      if (nobytes /= 8) then
         kret = -3
         IF (LHOOK) CALL DR_HOOK('OLDCMA_SET_ADDRESS',1,ZHOOK_HANDLE)
         return
      endif

      call PBSEEK(kunit, nobytes * kword_addr, 0, iret_pbio) ! Goto to new pos

      if (iret_pbio >= 0) then
         if (iret_pbio == nobytes * kword_addr) then ! Check against word bdry
            kret = kword_addr
         else
            kret = -4
         endif
      else
         kret = iret_pbio
      endif

      IF (LHOOK) CALL DR_HOOK('OLDCMA_SET_ADDRESS',1,ZHOOK_HANDLE)
      END SUBROUTINE oldCMA_SET_ADDRESS
