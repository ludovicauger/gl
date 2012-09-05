subroutine iniscat(idx)
!
!    DESCRIPTION
!    -----------
!    Define variables and arrays for scatter data
!
!    INTERFACE
!    ---------
!    CALL INISCAT(idx)
!     where   idx   =   stat block index
!
!    INISCAT is called from obstat/updsoft.F90
!   
!    EXTERNALS
!    --------
!      None
!
!    MODIFICATIONS
!    -------------
!
!     M. DAHOUI          ECMWF         2009/06/01          *Original*

use globvar
use obsdata
use statsoft
use bufrcodes
use general

implicit none

real :: zbinx_inc, zbinx_min, zbiny_inc, zbiny_min

integer, intent(in) :: idx

integer :: ii, jj, ix, iy, ia, iitm

logical :: lscatx, lscaty


do ia=1, sta(idx)%nbscatareas
  do ii=1, sta(idx)%nbbin
   do jj=1, sta(idx)%nbscateritems

      lscatx=.false.
      lscaty=.false.

      if (sta(idx)%scat_bin_x(ii,1,jj)==-99) then
         call abor1('iniscat:scatter binning parameters are required but not defined')
      else
         statscat(idx)%ScatG(ia,ii,jj)%nxscat=int((sta(idx)%scat_bin_x(ii,2,jj)-&
            sta(idx)%scat_bin_x(ii,1,jj))/real(sta(idx)%scat_bin_x(ii,3,jj)))
         zbinx_inc=sta(idx)%scat_bin_x(ii,3,jj)
         zbinx_min=sta(idx)%scat_bin_x(ii,1,jj)
         iitm=sta(idx)%scatitemx(jj)
         if (ifbkloc(iitm)/=nindef .or. iitm==80 .or. iitm==90) lscatx=.true.
      endif

      if (sta(idx)%scat_bin_y(ii,1,jj)==-99) then
         call abor1('iniscat:scatter binning parameters are required but not defined')
      else
         statscat(idx)%ScatG(ia,ii,jj)%nyscat=int((sta(idx)%scat_bin_y(ii,2,jj)-&
           sta(idx)%scat_bin_y(ii,1,jj))/real(sta(idx)%scat_bin_y(ii,3,jj)))
         zbiny_inc=sta(idx)%scat_bin_y(ii,3,jj)
         zbiny_min=sta(idx)%scat_bin_y(ii,1,jj)
         iitm=sta(idx)%scatitemy(jj)
         if (ifbkloc(iitm)/=nindef .or. iitm==80 .or. iitm==90) lscaty=.true.
      endif

      sta(idx)%lscatitem(ii,jj)=(lscatx .and. lscaty)
      if (sta(idx)%lscatitem(ii,jj)) then
         if (.not.associated(statscat(idx)%ScatG(ia,ii,jj)%zbinx)) then
           allocate(statscat(idx)%ScatG(ia,ii,jj)%zbinx(0:statscat(idx)%ScatG(ia,ii,jj)%nxscat))
        endif
         if (.not.associated(statscat(idx)%ScatG(ia,ii,jj)%zbiny)) then
            allocate(statscat(idx)%ScatG(ia,ii,jj)%zbiny(0:statscat(idx)%ScatG(ia,ii,jj)%nyscat))
         endif
        statscat(idx)%ScatG(ia,ii,jj)%zbinx(0)=zbinx_min
        statscat(idx)%ScatG(ia,ii,jj)%zbiny(0)=zbiny_min
        do ix=1, statscat(idx)%ScatG(ia,ii,jj)%nxscat
           statscat(idx)%ScatG(ia,ii,jj)%zbinx(ix)=statscat(idx)%ScatG(ia,ii,jj)%zbinx(ix-1) + zbinx_inc
        enddo
        do iy=1, statscat(idx)%ScatG(ia,ii,jj)%nyscat
           statscat(idx)%ScatG(ia,ii,jj)%zbiny(iy)=statscat(idx)%ScatG(ia,ii,jj)%zbiny(iy-1) + zbiny_inc
        enddo

        statscat(idx)%ScatG(ia,ii,jj)%zincx=zbinx_inc
        statscat(idx)%ScatG(ia,ii,jj)%zincy=zbiny_inc

        allocate(statscat(idx)%ScatG(ia,ii,jj)%scat4D(sta(idx)%nbflag,&
            statscat(idx)%ScatG(ia,ii,jj)%nxscat,statscat(idx)%ScatG(ia,ii,jj)%nyscat))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zmaxx(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zmaxy(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zminx(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zminy(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumx(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumy(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxx(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumyy(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxy(sta(idx)%nbflag))
        allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxy2(sta(idx)%nbflag))

        statscat(idx)%ScatG(ia,ii,jj)%zmaxx(:)=rindef
        statscat(idx)%ScatG(ia,ii,jj)%zmaxy(:)=rindef
        statscat(idx)%ScatG(ia,ii,jj)%zminx(:)=-1*rindef
        statscat(idx)%ScatG(ia,ii,jj)%zminy(:)=-1*rindef
        statscat(idx)%ScatG(ia,ii,jj)%zsumx(:)=0.
        statscat(idx)%ScatG(ia,ii,jj)%zsumy(:)=0.
        statscat(idx)%ScatG(ia,ii,jj)%zsumxx(:)=0.
        statscat(idx)%ScatG(ia,ii,jj)%zsumyy(:)=0.
        statscat(idx)%ScatG(ia,ii,jj)%zsumxy(:)=0.
        statscat(idx)%ScatG(ia,ii,jj)%zsumxy2(:)=0.
        statscat(idx)%ScatG(ia,ii,jj)%scat4D(:,:,:)=0
      endif
  enddo
 enddo
enddo

end
