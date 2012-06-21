subroutine odbscatamb(pfbk,kfbkdim,kbfbk,kindata,rindef)

! Select the 'correct' SCAT ambiguous wind.

use obsdata, only : irtyp, idtyp, idevt, iandp, idsta
use globvar, only : iverb

implicit none

integer, intent(in) :: kfbkdim,kbfbk,kindata
real, intent(inout) :: pfbk(kfbkdim,kbfbk)
real, intent(in)    :: rindef

!     Local variables

integer iskip,jj,icodetype
real zu1,zu2,zv1,zv2


iskip=1

do jj=1,kindata

  icodetype=int(pfbk(jj,irtyp))

  ! Set an event to mark the best SCAT ambiguous wind as used, the other as rejected.
  iskip=iskip-1
  if (iskip.gt.0) cycle

  if (icodetype==122.or.icodetype==300.or.icodetype==301) then    ! with type=SCAT
    if ((pfbk(jj  ,idtyp)==125).and.(pfbk(jj+1,idtyp)==124).and. &
        (pfbk(jj+2,idtyp)==125).and.(pfbk(jj+3,idtyp)==124)) then
      if (.not.btest(int(pfbk(jj  ,idsta)),31-30)) cycle
      zu1=pfbk(jj  ,iandp)
      zv1=pfbk(jj+1,iandp)
      zu2=pfbk(jj+2,iandp)
      zv2=pfbk(jj+3,iandp)
      if ((zu1/=rindef).and.(zv1/=rindef).and. &
          (zu2/=rindef).and.(zv2/=rindef)) then
        if ( (zu1*zu1+zv1*zv1).gt.(zu2*zu2+zv2*zv2) ) then
!          ! wind 2 is closer to the analysis, i.e. best
          if (iverb>2) print*,'select scat wind 2',jj,zu1,zv1,zu2,zv2
          pfbk(jj  ,idevt)=real(ibset(int(pfbk(jj  ,idevt)),31-10))
          pfbk(jj+1,idevt)=real(ibset(int(pfbk(jj+1,idevt)),31-10))
          pfbk(jj+2,idevt)=real(ibclr(int(pfbk(jj+2,idevt)),31-10))
          pfbk(jj+3,idevt)=real(ibclr(int(pfbk(jj+3,idevt)),31-10))

        else
!          ! wind 1 is closer to the analysis, i.e. best
          if (iverb>2) print*,'select scat wind 1',jj,zu1,zv1,zu2,zv2
          pfbk(jj  ,idevt)=real(ibclr(int(pfbk(jj  ,idevt)),31-10))
          pfbk(jj+1,idevt)=real(ibclr(int(pfbk(jj+1,idevt)),31-10))
          pfbk(jj+2,idevt)=real(ibset(int(pfbk(jj+2,idevt)),31-10))
          pfbk(jj+3,idevt)=real(ibset(int(pfbk(jj+3,idevt)),31-10))

        endif
      endif
      iskip=4
    endif
  endif
enddo

end subroutine odbscatamb
