#if !defined(CRAY) || defined(T3D)
      SUBROUTINE ABORT(CDmsg)
      implicit none
      CHARACTER*(*), intent(in) :: CDmsg
! === END OF INTERFACE BLOCK ===
      if (len(CDmsg) > 0) then
         print *,CDmsg
      endif
#ifdef T3D
      call tracebk
#endif
      call exit(1)
      end
#else
      SUBROUTINE dummy_ABORT_for_CRAY_PVP()
      print *,"dummy_ABORT_for_CRAY_PVP: You shouldn't call this"
      STOP
      END
#endif

