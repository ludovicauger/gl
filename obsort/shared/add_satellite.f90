      SUBROUTINE add_satellite(
     $     log_io,
     $     rname,
     $     num_sat,
     $     sat_id, nsat)

      implicit none

      integer, intent(in)    :: log_io
      real, intent(in)       :: rname(:)
      integer, intent(inout) :: num_sat
      integer, intent(inout) :: sat_id(:)
      integer, intent(inout) :: nsat(:)
! === END OF INTERFACE BLOCK ===
      integer j, max_statid_len, max_satellites
      character(len=size(rname)) ch_statid
      integer statid
      logical sat_found

      max_statid_len = size(rname)
      do j=1,max_statid_len
         ch_statid(j:j) = achar(int(rname(j)))
      enddo
      read(ch_statid,'(i8)') statid

      sat_found = .FALSE.
      max_satellites = size(sat_id)
      do j=1,num_sat
         if (sat_id(j) == statid) then
            nsat(j) = nsat(j) + 1
            sat_found = .TRUE.
            exit                ! do j=1,num_sat
         endif
      enddo

      if (sat_found) return

      num_sat = num_sat + 1
      if (num_sat > max_satellites) then
         write(log_io,*)
     $        'ADD_SATELLITE: Exceeded max. no. of satellites=',
     $        max_satellites
         return
      endif

      sat_id(num_sat) = statid
      nsat(num_sat) = 1

      END SUBROUTINE add_satellite




