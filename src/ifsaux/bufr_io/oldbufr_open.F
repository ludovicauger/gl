      SUBROUTINE oldBUFR_OPEN(kunit, cdfilnam, cdmode,                  &
     &                        kinfo, kinfo_len, kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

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
      CHARACTER(LEN=*), intent(in) :: cdfilnam ! Filename
      CHARACTER(LEN=*), intent(in) :: cdmode   ! Open mode: 'r'=read,
                                            ! 'w'=write, 'a'=append
      INTEGER(KIND=JPIM), intent(in)  :: kinfo_len     ! Length of the info vector
!***  Output variables
      INTEGER(KIND=JPIM), intent(out) :: kunit         ! PBIO file pointer
      INTEGER(KIND=JPIM), intent(out) :: kret          ! Return code
                                            !  0 = OK
                                            ! -1 = Couldn't open file
                                            ! -2 = Invalid file name
                                            ! -3 = Invalid open mode
                                            ! -4 = Invalid BUFR-file
      INTEGER(KIND=JPIM), intent(out) :: kinfo(kinfo_len)
                                ! Information vector (if mode='r')
                                ! (1) = BUFR-file length in bytes
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      LOGICAL :: ll_open_read, ll_buffer_data, ll_file_exist
      INTEGER(KIND=JPIM) :: j ,iret_pbio
      INTEGER(KIND=JPIM) :: ifile_size, iedition
      INTEGER(KIND=JPIM) :: i_info(2), i_tmp(8)

!-----------------------------------------------------------------------
!
!     1. Determine the open mode and open the file
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_OPEN',0,ZHOOK_HANDLE)
      ll_open_read = (cdmode(1:1) == 'r' .or. cdmode(1:1) == 'R')

      if (ll_open_read .and. kinfo_len > 0)     kinfo(:) = 0

      if (ll_open_read) then
         inquire(file=cdfilnam, exist=ll_file_exist)
         if (.not. ll_file_exist) then
            kret = -1
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_OPEN',1,ZHOOK_HANDLE)
            return
         endif
      endif

      call PBOPEN(kunit, cdfilnam, cdmode(1:1), iret_pbio)
      kret = iret_pbio

      if (len_trim(cdmode) > 1) then
#if defined(NECSX)
         ll_buffer_data = .FALSE.
#else
         ll_buffer_data = (cdmode(2:2) == 'B')
#endif
         if (ll_buffer_data) then
            if (ll_open_read) then
               call UTIL_STAT(kunit, ifile_size)
               call UTIL_ALLOC_IOBUF(kunit, ifile_size, iret_pbio)
            else
               call UTIL_ALLOC_IOBUF(kunit, -1, iret_pbio)
            endif
            kret = iret_pbio
         endif
      else
         ll_buffer_data = .FALSE.
      endif

!-----------------------------------------------------------------------
!
!     2. Get some (advance) information to aid memory allocation etc.
!        ------------------------------------------------------------
!

      if (kret == 0 .and. ll_open_read .and. kinfo_len > 0) then

!
!     2.1 Get file size in bytes
!

         ifile_size = 0
         iedition   = 0

         call UTIL_STAT(kunit, ifile_size)

!         if (ifile_size >= 8) then
!            call PBREAD2(kunit, i_tmp, size(tmp), iret_pbio)
!            if
!            call PBSEEK(kunit, 0, 0, iret_pbio)
!         endif

         i_info(1) = ifile_size
!         i_info(2) = iedition
         i_info(2) = 2

         do j=1,min(size(i_info),kinfo_len)
            kinfo(j) = i_info(j)
         enddo

         if (mod(ifile_size,2) /= 0) then
            kret = -4
         endif

      endif

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_OPEN',1,ZHOOK_HANDLE)
      END SUBROUTINE oldBUFR_OPEN
