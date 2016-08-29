      SUBROUTINE OLDCMA_OPEN(KUNIT, CDFILNAM, CDMODE,                   &
     &                    KINFO, KINFO_LEN, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

!
!***  SUBROUTINE oldCMA_OPEN(kunit, cdfilnam, cdmode, kinfo, kinfo_len, kret)
!
!     Sami Saarinen, ECMWF, 19/8/95
!     Sami Saarinen, ECMWF, 12/11/97 : gradually becomes obsolete
!
!***  Purpose:
!
!     To open a Comprehensive Memory Array (CMA) file for read/write or append
!
!***  Externals:
!
!     PBOPEN     - Opens file (via pbio)
!     oldCMA_READ   - Reads a bit of information from DDRs
!     PBSEEK     - Repositions file to the beginning of the next DDR
!     UTIL_STAT  - Gets the length of the CMA-file (r/o) in bytes (C-routine)
!     oldCMA_REWIND - Repositions file to the beginning
!
!***  Notes:
!
!     Coded in Fortran-90
!
!***  Input variables
      CHARACTER(LEN=*), INTENT(IN) :: CDFILNAM ! Filename
      CHARACTER(LEN=*), INTENT(IN) :: CDMODE   ! Open mode: 'r'=read,
                                            ! 'w'=write, 'a'=append
      INTEGER(KIND=JPIM), INTENT(IN)  :: KINFO_LEN     ! Length of the info vector
!***  Output variables
      INTEGER(KIND=JPIM), INTENT(OUT) :: KUNIT         ! PBIO file pointer
      INTEGER(KIND=JPIM), INTENT(OUT) :: KRET          ! Return code
                                            !  0 = OK
                                            ! -1 = Couldn't open file
                                            ! -2 = Invalid file name
                                            ! -3 = Invalid open mode
                                            ! -4 = Invalid file length
      INTEGER(KIND=JPIM), INTENT(OUT) :: KINFO(KINFO_LEN)
                                ! Information vector (if mode='r')
                                ! (1) = # of DDRs
                                ! (2) = total length of DDRs in dp-words
                                ! (3) = # of observations/reports
                                ! (4) = total length of report data
                                ! (5) = maximum report length
                                ! (6) = maximum observation type
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      LOGICAL :: LL_OPEN_READ, LL_FIRST_DDR, LL_FILE_EXIST
      INTEGER(KIND=JPIM) :: IRET_PBIO, J, ICHUNK
      INTEGER(KIND=JPIM) :: INEXT_DDR_LEN
      INTEGER(KIND=JPIM) :: INUM_DDRS, ILEN_DDRS, ILEN_CMA, ILEN_TOTAL
      REAL(KIND=JPRB) :: ZINFO(6), ZTMP(64)
      INTEGER(KIND=JPIM) :: NOBYTES
      REAL(KIND=JPRB) :: ZITEM

!-----------------------------------------------------------------------
!
!     1. Determine the open mode and open the file
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDCMA_OPEN',0,ZHOOK_HANDLE)
      LL_OPEN_READ = (CDMODE(1:1) == 'r' .OR. CDMODE(1:1)  == 'R')

      IF (LL_OPEN_READ .AND. KINFO_LEN > 0)     KINFO(:) = 0

      IF (LL_OPEN_READ) THEN
         INQUIRE(FILE=CDFILNAM, EXIST=LL_FILE_EXIST)
         IF (.NOT. LL_FILE_EXIST) THEN
            KRET = -1
            IF (LHOOK) CALL DR_HOOK('OLDCMA_OPEN',1,ZHOOK_HANDLE)
            RETURN
         ENDIF
      ENDIF

      CALL PBOPEN(KUNIT, CDFILNAM, CDMODE(1:1), IRET_PBIO)
      KRET = IRET_PBIO

!-----------------------------------------------------------------------
!
!     2. Get some (advance) information from DDR to aid memory allocation etc.
!        ---------------------------------------------------------------------
!

      INQUIRE(IOLENGTH=NOBYTES) ZITEM
      IF (NOBYTES /= 8) THEN
         KRET = -3
         IF (LHOOK) CALL DR_HOOK('OLDCMA_OPEN',1,ZHOOK_HANDLE)
         RETURN
      ENDIF

      IF (KRET == 0 .AND. LL_OPEN_READ .AND. KINFO_LEN > 0) THEN

!
!     2.0 Get the length of the CMA-file in bytes
!

         CALL UTIL_STAT(KUNIT, ILEN_TOTAL)

!
!     2.1 Loop over the all DDR-blocks found
!

         ZINFO(:) = 0
         LL_FIRST_DDR = .TRUE.
         INUM_DDRS = 0
         ILEN_DDRS = 0
         ICHUNK = SIZE(ZTMP)

         LOOP : DO
            CALL OLDCMA_READ(KUNIT, ZTMP, ICHUNK, -1, IRET_PBIO)

            IF (LL_FIRST_DDR) THEN
               ZINFO(3) = ZTMP(27) !  # of observations/reports
!***  Warning:                 ^^  index is (very much) subject to change !!!
               ZINFO(4) = ZTMP(51) !  total length of report data
!***  Warning:                 ^^  index is (very much) subject to change !!!
               ZINFO(5) = ZTMP(22) !  max len of CMA-report
!***  Warning:                 ^^  index is (very much) subject to change !!!
               ZINFO(6) = ZTMP(26) !  max obstype
!***  Warning:                 ^^  index is (very much) subject to change !!!
               LL_FIRST_DDR = .FALSE.
            ENDIF

            INUM_DDRS = INUM_DDRS + 1       ! # of DDRs
            ILEN_DDRS = ILEN_DDRS + ZTMP(1) ! total length of DDRs
!***  Warning:                    ^^^^^^^^^   may, but unlikely to change !!!

            INEXT_DDR_LEN = ZTMP(8)
!***  Warning:                   ^  the index may change !!!

            IF (INEXT_DDR_LEN <= 0) EXIT LOOP

            CALL PBSEEK(KUNIT, NOBYTES * ILEN_DDRS, 0, IRET_PBIO)
            ICHUNK = 8
         ENDDO LOOP

         ZINFO(1) = INUM_DDRS
         ZINFO(2) = ILEN_DDRS

!
!     2.2 Check that file length agree with DDRs + CMA lengths
!

         ILEN_CMA = ZINFO(4)

         IF (ILEN_TOTAL /= NOBYTES*(ILEN_DDRS + ILEN_CMA)) THEN
            KRET = -4           ! Error
         ENDIF

!
!     2.3 Copy as much as possible from "zinfo" to "kinfo"
!

         DO J=1,MIN(SIZE(ZINFO),KINFO_LEN)
            KINFO(J) = ZINFO(J)
         ENDDO

!
!     2.4 Reposition the file to beginning as if nothing happened
!

         CALL OLDCMA_REWIND(KUNIT, IRET_PBIO)

      ENDIF

      IF (LHOOK) CALL DR_HOOK('OLDCMA_OPEN',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDCMA_OPEN
