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
      END SUBROUTINE add_satellite
