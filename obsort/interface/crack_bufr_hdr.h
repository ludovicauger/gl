      SUBROUTINE crack_bufr_hdr(
     $        log_io, n, offset,
     $        BUFR_LEN, BUFR_PTR, BUFR_ARRAY,
     $        obs_type, obs_subtype, nbodies)
      implicit none
      integer, intent(in)  :: log_io, n, offset
      integer, intent(in)  :: BUFR_LEN(:), BUFR_PTR(:), BUFR_ARRAY(:)
      integer, intent(out) :: obs_type(:), obs_subtype(:), nbodies(:)
      END SUBROUTINE crack_bufr_hdr
