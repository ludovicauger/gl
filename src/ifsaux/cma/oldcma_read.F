#ifdef T3D
#ifdef CRAY
#undef CRAY
!!!!/* Since T3D is an IEEE-machine */
#endif
#endif
      SUBROUTINE OLDCMA_READ(KUNIT, PBUF, KBUFSIZE, KWHAT, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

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
      INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! PBIO file pointer
      INTEGER(KIND=JPIM), INTENT(IN) :: KWHAT ! Type of read:
                                   ! 0 = Read all DDRs into the buffer
                                   ! 1 = Read the next report
                                   ! n = Read the 'n' next reports
                                   !-1 = Read all the remaining reports
                                   !     or up to kbufsize w/o checking
                                   !     how many reports actually read
      INTEGER(KIND=JPIM), INTENT(IN) :: KBUFSIZE ! Length of the input pbuf-array
!***  Output variables
      REAL(KIND=JPRB), INTENT(OUT):: PBUF(KBUFSIZE)  ! Input array
      INTEGER(KIND=JPIM), INTENT(OUT):: KRET  ! Return code:
                                   !   >= 0 , # of dp-words read
                                   ! -1 = Error in reading data
                                   ! -2 = kbufsize was not large
                                   !      enough to hold all the data
                                   ! -3 = Real size not equal to 8 (bytes)
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM) :: IRET_PBIO
      INTEGER(KIND=JPIM) :: IREPORTS, IBUFREAD
      INTEGER(KIND=JPIM) :: IBACK_OFF
      INTEGER(KIND=JPIM) :: ILEN_BLOCK, INEXT_DDR_LEN, IPBUF
      INTEGER(KIND=JPIM) :: ICURRENT_POS, INEW_POS
      INTEGER(KIND=JPIM) :: NOBYTES
      REAL(KIND=JPRB) :: ZITEM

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
      IF (KWHAT ==  0) CALL OLDCMA_REWIND(KUNIT, IRET_PBIO)

!
!     1.2 Perform the read up to kbufsize-words and check the validity
!         of the data:
!         - the return code from PBIO must be non-negative
!         - number of bytes read must be divisible by 8
!
!     Actual number of words read is stored in ibufread.
!

      INQUIRE(IOLENGTH=NOBYTES) ZITEM
      IF (NOBYTES /= 8) THEN
         KRET = -3
         IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
         RETURN
      ENDIF

      CALL PBREAD2(KUNIT, PBUF, NOBYTES * KBUFSIZE, IRET_PBIO)

      IF (  IRET_PBIO <  0 .OR.                                         &
     &     (IRET_PBIO >  0 .AND. MOD(IRET_PBIO, NOBYTES) /= 0) ) THEN
         KRET = -1
         IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
         RETURN
      ENDIF

      IBUFREAD = IRET_PBIO/NOBYTES

#ifdef CRAY
!
!     1.3 In case of Cray PVP, convert data from IEEE to CRAY-repr.
!         Disable and reset floating point interrupts before & after.
!
      IF (IBUFREAD > 0) THEN
#ifndef NO_IEEE
         CALL CLEARFI()
         CALL IEG2CRAY(8, IBUFREAD, PBUF, 0, PBUF, 1)
         CALL SETFI()
#endif
      ENDIF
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

      KRET  = IBUFREAD          ! Number of 8 bytes words read

!
!     2.1 No checks are performed if data is read in a "one-shot"
!
!     *** It is under users' responsobility to provide enough space
!         so that complete set of reports fits into the given array ***
!

      IF (KWHAT  < 0)  THEN
        IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
        RETURN
      ENDIF

      IPBUF = 0                 ! Pointer to the beginning of array minus 1
      IBACK_OFF = 0             ! Number of words to back off at the end

      IF (KWHAT == 0) THEN

!
!     2.2 Data contains DDR-block
!         Return normally (after backing off) when all DDRs are found.
!         Return abnormally (kret < 0) if not enough data in pbuf.
!

         INEXT_DDR_LEN = IBUFREAD  ! Guess the length of the next DDR-block

         DO WHILE (INEXT_DDR_LEN > 0)
            IF (IPBUF + 1 > IBUFREAD) THEN
!***  Warning:        ^^^   may, but unlikely to change !!!
               KRET = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               RETURN
            ENDIF

            ILEN_BLOCK = PBUF(IPBUF + 1) ! Actual length of current DDR-block
!***  Warning:                      ^^^   may, but unlikely to change !!!

            IF (IPBUF + ILEN_BLOCK > IBUFREAD) THEN
               KRET = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               RETURN
            ENDIF


            IF (IPBUF + 8 > IBUFREAD) THEN !
!***  Warning:        ^^^   may change !!!
               KRET = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               RETURN
            ENDIF

            INEXT_DDR_LEN = PBUF(IPBUF + 8) ! Length of the next DDR-block
!***  Warning:                         ^^^   may change !!!
            IPBUF = IPBUF + ILEN_BLOCK
         ENDDO


      ELSE

!
!     2.3 Data is pure observational/report data
!         Return normally (after backing off) when required number of obs found.
!         Return abnormally (kret < 0) if not enough data in pbuf.
!

         IREPORTS = 0           ! Number of reports found so far

         DO WHILE (IREPORTS < KWHAT)
            IF (IPBUF + 1 > IBUFREAD) THEN
!***  Warning:        ^^^   may, but unlikely to change !!!
               KRET = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               RETURN
            ENDIF

            ILEN_BLOCK = PBUF(IPBUF + 1)
!***  Warning:                      ^^^   may, but unlikely to change !!!

            IF (IPBUF + ILEN_BLOCK > IBUFREAD) THEN
!***  Warning:        ^^^^^^^^^^^^   may, but unlikely to change !!!
               KRET = -2
               IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
               RETURN
            ENDIF

            IPBUF = IPBUF + ILEN_BLOCK
!***  Warning:            ^^^^^^^^^^^^   may, but unlikely to change !!!

            IREPORTS = IREPORTS + 1
         ENDDO

      ENDIF

!-----------------------------------------------------------------------
!
!     3. Determine how much (if any) to back off and reposition the file
!        ---------------------------------------------------------------
!

      IBACK_OFF = IBUFREAD - IPBUF ! Number of words to back off

      IF (IBACK_OFF > 0) THEN
         CALL PBSEEK(KUNIT, 0, 1, IRET_PBIO) ! Get current position in bytes
         ICURRENT_POS = IRET_PBIO/NOBYTES    ! ... and in words (modulo 8)
         INEW_POS     = ICURRENT_POS - IBACK_OFF
         CALL PBSEEK(KUNIT, NOBYTES * INEW_POS, 0, IRET_PBIO) ! Goto to new pos
      ENDIF

!
!     3.1 The actual number words needed
!

      KRET = IPBUF

      IF (LHOOK) CALL DR_HOOK('OLDCMA_READ',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDCMA_READ
