#ifdef FUJITSU
      subroutine mpei_abort(cdmess)
      character cdmess*(*)
      logical opened
c     call mpei_wrmsg(.true.)
      print *,cdmess
      inquire(unit=6,opened=opened)
      if (opened) close(6)
      call vpp_abort()
      return
      end

#else
      subroutine mpei_abort(cdmess)
      character cdmess*(*)
      logical opened
      call mpei_wrmsg(.true.)
      print '(1x,a)','MPEI_ABORT: '//cdmess
#ifdef CRAY
      call tracebk
#endif
      inquire(unit=6,opened=opened)
      if (opened) close(6)
      call util_abort()
      stop 'MPEI_ABORT'
      end
#endif
