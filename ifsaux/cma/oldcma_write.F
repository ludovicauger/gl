#ifdef T3D
#ifdef CRAY
#undef CRAY
!!!!/* Since T3D is an IEEE-machine */
#endif
#endif
      SUBROUTINE oldCMA_WRITE(kunit, pbuf, kbufsize, kwhat, kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

!
!***  SUBROUTINE oldCMA_WRITE(kunit, pbuf, kbufsize, kwhat, kret)
!
!     Sami Saarinen, ECMWF, 19/8/95
!     Sami Saarinen, ECMWF, 12/11/97 : gradually becomes obsolete
!
!***  Purpose:
!
!     To write data to the Comprehensive Memory Array (CMA) file
!
!***  Externals:
!
!     PBWRITE    - Writes specified number of bytes to the CMA-file
!
!     Applicable to Cray PVP-versions only:
!
!     CRAY2IEG   - Converts Cray/PVP 64-bit f.p. to 64-bit IEEE-f.p.
!     CLEARFI    - Clears the floating point interrupts
!     SETFI      - Resets the floating point interrupts
!
!***  Notes:
!
!     Coded in Fortran-90
!
!*** Input variables
      INTEGER(KIND=JPIM), intent(in) :: kunit ! PBIO file pointer
      INTEGER(KIND=JPIM), intent(in) :: kwhat ! Type of write:
                                   ! 0 = Write/update DDRs at the beginning
                                   !-1 = Write all the reports in pbuf
      INTEGER(KIND=JPIM), intent(in) :: kbufsize ! Length of the output pbuf-array
      REAL(KIND=JPRB), intent(in) :: pbuf(kbufsize)  ! Output array
!***  Output variables
      INTEGER(KIND=JPIM), intent(out):: kret  ! Return code:
                                   !   >= 0 , # of dp-words written
                                   ! -1 = Error in writing data
                                   ! -3 = Real size not equal to 8 (bytes)
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM) :: ibufsize, ibufwritten, iret_pbio
      INTEGER(KIND=JPIM) :: nobytes
      REAL(KIND=JPRB) :: zitem
#ifdef CRAY
#ifndef CMA_STACK_SIZE
#define CMA_STACK_SIZE 32 * 512
#endif
      INTEGER(KIND=JPIM), PARAMETER :: jp_bufsize = CMA_STACK_SIZE
      REAL(KIND=8) :: ztmp(jp_bufsize)
#endif

!-----------------------------------------------------------------------
!
!     1. Reposition the file at the beginning if writing DDRs
!        ----------------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',0,ZHOOK_HANDLE)
      if (kwhat ==  0) call oldCMA_REWIND(kunit, iret_pbio)

!-----------------------------------------------------------------------
!
!     2. Write data into the file
!        ------------------------
!

      inquire(iolength=nobytes) zitem
      if (nobytes /= 8) then
         kret = -3
         IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',1,ZHOOK_HANDLE)
         return
      endif

      ibufwritten = 0

      do while (ibufwritten < kbufsize)
#ifdef CRAY
!
!     2.1 Exclusive for Cray PVP versions only:
!         Data is written in max chunks of CMA_STACK_SIZE -words
!         (a /lib/cpp definable parameter)
!
#define zbuf ztmp
         ibufsize = min(jp_bufsize, kbufsize - ibufwritten)
#ifndef NO_IEEE
         call CLEARFI()
         call CRAY2IEG(8, ibufsize, ztmp, 0, pbuf(ibufwritten+1), 1)
         call SETFI()
#else
         ztmp(1:ibufsize) = pbuf(ibufwritten+1:ibufwritten+ibufsize)
#endif
#else
!
!     2.2 All other machines write data in a "one-shot"
!
#define zbuf pbuf
         ibufsize = kbufsize
#endif
         call PBWRITE(kunit, zbuf, nobytes * ibufsize, iret_pbio)

         if ( iret_pbio <  0 .or.                                       &
     &        iret_pbio /= nobytes * ibufsize ) then
            kret = -1
            IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',1,ZHOOK_HANDLE)
            return
         endif

         ibufwritten = ibufwritten + ibufsize
      enddo

      kret = ibufwritten

      IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',1,ZHOOK_HANDLE)

#undef zbuf

      END SUBROUTINE oldCMA_WRITE
