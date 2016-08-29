      SUBROUTINE OLDBUFR_OPEN(KUNIT, CDFILNAM, CDMODE,                  &
     &                        KINFO, KINFO_LEN, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

!
!***  SUBROUTINE BUFR_OPEN(kunit, cdfilnam, cdmode, kinfo, kinfo_len, kret)
!
!     Sami Saarinen, ECMWF, 19/10/95
!
!***  Purpose:
!
!     To open BUFR file for read/write or append
!
!***  Externals:
!
!     PBOPEN      - Opens file (via pbio)
!     BUFR_STAT   - Gets BUFR-file length in bytes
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
                                            ! -4 = Invalid BUFR-file
      INTEGER(KIND=JPIM), INTENT(OUT) :: KINFO(KINFO_LEN)
                                ! Information vector (if mode='r')
                                ! (1) = BUFR-file length in bytes
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      LOGICAL :: LL_OPEN_READ, LL_BUFFER_DATA, LL_FILE_EXIST
      INTEGER(KIND=JPIM) :: J ,IRET_PBIO
      INTEGER(KIND=JPIM) :: IFILE_SIZE, IEDITION
      INTEGER(KIND=JPIM) :: I_INFO(2), I_TMP(8)

!-----------------------------------------------------------------------
!
!     1. Determine the open mode and open the file
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_OPEN',0,ZHOOK_HANDLE)
      LL_OPEN_READ = (CDMODE(1:1) == 'r' .OR. CDMODE(1:1) == 'R')

      IF (LL_OPEN_READ .AND. KINFO_LEN > 0)     KINFO(:) = 0

      IF (LL_OPEN_READ) THEN
         INQUIRE(FILE=CDFILNAM, EXIST=LL_FILE_EXIST)
         IF (.NOT. LL_FILE_EXIST) THEN
            KRET = -1
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_OPEN',1,ZHOOK_HANDLE)
            RETURN
         ENDIF
      ENDIF

      CALL PBOPEN(KUNIT, CDFILNAM, CDMODE(1:1), IRET_PBIO)
      KRET = IRET_PBIO

      IF (LEN_TRIM(CDMODE) > 1) THEN
#if defined(NECSX)
         LL_BUFFER_DATA = .FALSE.
#else
         LL_BUFFER_DATA = (CDMODE(2:2) == 'B')
#endif
         IF (LL_BUFFER_DATA) THEN
            IF (LL_OPEN_READ) THEN
               CALL UTIL_STAT(KUNIT, IFILE_SIZE)
               CALL UTIL_ALLOC_IOBUF(KUNIT, IFILE_SIZE, IRET_PBIO)
            ELSE
               CALL UTIL_ALLOC_IOBUF(KUNIT, -1, IRET_PBIO)
            ENDIF
            KRET = IRET_PBIO
         ENDIF
      ELSE
         LL_BUFFER_DATA = .FALSE.
      ENDIF

!-----------------------------------------------------------------------
!
!     2. Get some (advance) information to aid memory allocation etc.
!        ------------------------------------------------------------
!

      IF (KRET == 0 .AND. LL_OPEN_READ .AND. KINFO_LEN > 0) THEN

!
!     2.1 Get file size in bytes
!

         IFILE_SIZE = 0
         IEDITION   = 0

         CALL UTIL_STAT(KUNIT, IFILE_SIZE)

!         if (ifile_size >= 8) then
!            call PBREAD2(kunit, i_tmp, size(tmp), iret_pbio)
!            if
!            call PBSEEK(kunit, 0, 0, iret_pbio)
!         endif

         I_INFO(1) = IFILE_SIZE
!         i_info(2) = iedition
         I_INFO(2) = 2

         DO J=1,MIN(SIZE(I_INFO),KINFO_LEN)
            KINFO(J) = I_INFO(J)
         ENDDO

         IF (MOD(IFILE_SIZE,2) /= 0) THEN
            KRET = -4
         ENDIF

      ENDIF

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_OPEN',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDBUFR_OPEN
