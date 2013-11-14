#ifdef T3D
#ifdef CRAY
#undef CRAY
!!!!/* Since T3D is an IEEE-machine */
#endif
#endif
      SUBROUTINE oldCMA_READ(kunit, pbuf, kbufsize, kwhat, kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

!
!***  SUBROUTINE oldCMA_READ(kunit, pbuf, kbufsize, kwhat, kret)
!
!     Sami Saarinen, ECMWF, 19/8/95
!     Sami Saarinen, ECMWF, 12/11/97 : gradually becomes obsolete
!
!***  Purpose:
!
!     To read data from the Comprehensive Memory Array (CMA) file
!
!***  Externals:
!
!     PBREAD2    - Reads specified number of bytes from the CMA-file
!     PBSEEK     - Repositions file if necessary
!     oldCMA_REWIND - Repositions file to the beginning
!
!     Applicable to Cray PVP-versions only:
!
!     IEG2CRAY   - Converts 64-bit IEEE-f.p. to Cray/PVP 64-bit f.p.
!     CLEARFI    - Clears the floating point interrupts
!     SETFI      - Resets the floating point interrupts
!
!***  Notes:
!
!     Coded in Fortran-90
!
!***  Input variables
      INTEGER(KIND=JPIM), intent(in) :: kunit ! PBIO file pointer
      INTEGER(KIND=JPIM), intent(in) :: kwhat ! Type of read:
                                   ! 0 = Read all DDRs into the buffer
                                   ! 1 = Read the next report
                                   ! n = Read the 'n' next reports
                                   !-1 = Read all the remaining reports
                                   !     or up to kbufsize w/o checking
                                   !     how many reports actually read
      INTEGER(KIND=JPIM), intent(in) :: kbufsize ! Length of the input pbuf-array
!***  Output variables
      REAL(KIND=JPRB), intent(out):: pbuf(kbufsize)  ! Input array
      INTEGER(KIND=JPIM), intent(out):: kret  ! Return code:
                                   !   >= 0 , # of dp-words read
                                   ! -1 = Error in reading data
                                   ! -2 = kbufsize was not large
                                   !      enough to hold all the data
                                   ! -3 = Real size not equal to 8 (bytes)
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM) :: iret_pbio
      INTEGER(KIND=JPIM) :: ireports, ibufread
      INTEGER(KIND=JPIM) :: iback_off
      INTEGER(KIND=JPIM) :: ilen_block, inext_ddr_len, ipbuf
      INTEGER(KIND=JPIM) :: icurrent_pos, inew_pos
      INTEGER(KIND=JPIM) :: nobytes
      REAL(KIND=JPRB) :: zitem

!-----------------------------------------------------------------------
!
!     1. Read a block of data from CMA-file
!        ----------------------------------
!
!
!     1.1 Rewind file if DDR's were needed
!         --------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',0,ZHOOK_HANDLE)
      if (kwhat ==  0) call oldCMA_REWIND(kunit, iret_pbio)

!
!     1.2 Perform the read up to kbufsize-words and check the validity
!         of the data:
!         - the return code from PBIO must be non-negative
!         - number of bytes read must be divisible by 8
!
!     Actual number of words read is stored in ibufread.
!

      inquire(iolength=nobytes) zitem
      if (nobytes /= 8) then
         kret = -3
         IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
         return
      endif

      call PBREAD2(kunit, pbuf, nobytes * kbufsize, iret_pbio)

      if (  iret_pbio <  0 .or.                                         &
     &     (iret_pbio >  0 .and. mod(iret_pbio, nobytes) /= 0) ) then
         kret = -1
         IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
         return
      endif

      ibufread = iret_pbio/nobytes

#ifdef CRAY
!
!     1.3 In case of Cray PVP, convert data from IEEE to CRAY-repr.
!         Disable and reset floating point interrupts before & after.
!
      if (ibufread > 0) then
#ifndef NO_IEEE
         call CLEARFI()
         call IEG2CRAY(8, ibufread, pbuf, 0, pbuf, 1)
         call SETFI()
#endif
      endif
#endif

!-----------------------------------------------------------------------
!
!     2. Make a quick check of the contents of the data
!        ----------------------------------------------
!
!
!     2.0 Check that either
!        - all DDR-blocks are read in
!        - all required observational data is read in
!

      kret  = ibufread          ! Number of 8 bytes words read

!
!     2.1 No checks are performed if data is read in a "one-shot"
!
!     *** It is under users' responsobility to provide enough space
!         so that complete set of reports fits into the given array ***
!

      if (kwhat  < 0)  THEN
        IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
        RETURN
      ENDIF

      ipbuf = 0                 ! Pointer to the beginning of array minus 1
      iback_off = 0             ! Number of words to back off at the end

      if (kwhat == 0) then

!
!     2.2 Data contains DDR-block
!         Return normally (after backing off) when all DDRs are found.
!         Return abnormally (kret < 0) if not enough data in pbuf.
!

         inext_ddr_len = ibufread  ! Guess the length of the next DDR-block

         do while (inext_ddr_len > 0)
            if (ipbuf + 1 > ibufread) then
!***  Warning:        ^^^   may, but unlikely to change !!!
               kret = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               return
            endif

            ilen_block = pbuf(ipbuf + 1) ! Actual length of current DDR-block
!***  Warning:                      ^^^   may, but unlikely to change !!!

            if (ipbuf + ilen_block > ibufread) then
               kret = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               return
            endif


            if (ipbuf + 8 > ibufread) then !
!***  Warning:        ^^^   may change !!!
               kret = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               return
            endif

            inext_ddr_len = pbuf(ipbuf + 8) ! Length of the next DDR-block
!***  Warning:                         ^^^   may change !!!
            ipbuf = ipbuf + ilen_block
         enddo


      else

!
!     2.3 Data is pure observational/report data
!         Return normally (after backing off) when required number of obs found.
!         Return abnormally (kret < 0) if not enough data in pbuf.
!

         ireports = 0           ! Number of reports found so far

         do while (ireports < kwhat)
            if (ipbuf + 1 > ibufread) then
!***  Warning:        ^^^   may, but unlikely to change !!!
               kret = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               return
            endif

            ilen_block = pbuf(ipbuf + 1)
!***  Warning:                      ^^^   may, but unlikely to change !!!

            if (ipbuf + ilen_block > ibufread) then
!***  Warning:        ^^^^^^^^^^^^   may, but unlikely to change !!!
               kret = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               return
            endif

            ipbuf = ipbuf + ilen_block
!***  Warning:            ^^^^^^^^^^^^   may, but unlikely to change !!!

            ireports = ireports + 1
         enddo

      endif

!-----------------------------------------------------------------------
!
!     3. Determine how much (if any) to back off and reposition the file
!        ---------------------------------------------------------------
!

      iback_off = ibufread - ipbuf ! Number of words to back off

      if (iback_off > 0) then
         call PBSEEK(kunit, 0, 1, iret_pbio) ! Get current position in bytes
         icurrent_pos = iret_pbio/nobytes    ! ... and in words (modulo 8)
         inew_pos     = icurrent_pos - iback_off
         call PBSEEK(kunit, nobytes * inew_pos, 0, iret_pbio) ! Goto to new pos
      endif

!
!     3.1 The actual number words needed
!

      kret = ipbuf

      IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
      END SUBROUTINE oldCMA_READ
