      subroutine ncreadtime(ncid,time,tlen,lverbose)
      use netcdf
      integer, INTENT(IN) :: ncid,tlen
      logical, INTENT(IN) :: lverbose
      integer, INTENT(OUT) :: time(tlen)
      integer :: vid
!
      icodr=nf90_inq_varid(ncid,'time',vid)
      if (icodr/=nf90_noerr) then
        print *,' ncreadtime: erreur variable time '            &
               ,'->',nf90_strerror(icodr)
        stop       
      else
        icodr=nf90_get_var(ncid,vid,time)
        if (icodr/=nf90_noerr) then
          print *,' ncreadtime: erreur lecture variable time '          &
                 ,'->',nf90_strerror(icodr)
        else
          if (lverbose) then
            print *,' ncreadtime:lecture variable time '
          endif
        endif
      endif
      return
      end
