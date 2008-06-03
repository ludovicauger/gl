subroutine odbscatamb(podb,kfbkdim,kcols,kindata,pindef)

! Select the 'correct' SCAT ambiguous wind.

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli         Add support for ASCAT

use obsdata, only : irtyp, idtyp, idevt, iandp, idsta, irlon, irlat
use globvar, only : iverb

implicit none

integer,      intent(in)    :: kfbkdim,kcols,kindata
real(kind=8), intent(inout) :: podb(kfbkdim,0:kcols)
real,         intent(in)    :: pindef

!     Local variables

integer iskip,jj,icodetype
real zu1,zu2,zv1,zv2


iskip=1

do jj=1,kindata

  icodetype=int(podb(jj,irtyp))

  ! Set an event to mark the best SCAT ambiguous wind as used, the other as rejected.
  iskip=iskip-1
  if (iskip.gt.0) cycle

  if (icodetype==122.or.icodetype==139.or.icodetype==300.or.icodetype==301) then    ! with type=SCAT
!   original case: 2 active solutions EXACTLY permitted, none has the status rejected, selection of the closer wind
    if ((podb(jj  ,idtyp)==125).and.(podb(jj+1,idtyp)==124).and. &
        (podb(jj+2,idtyp)==125).and.(podb(jj+3,idtyp)==124).and. &
        (podb(jj,irlat)==podb(jj+2,irlat)).and.(podb(jj,irlon)==podb(jj+2,irlon)).and. &
        (btest(int(podb(jj  ,idsta)),31-30)).and.(btest(int(podb(jj+2,idsta)),31-30)).and. &
        (.not.btest(int(podb(jj  ,idsta)),31-28)).and..not.(btest(int(podb(jj+2,idsta)),31-28))) then
      zu1=podb(jj  ,iandp)
      zv1=podb(jj+1,iandp)
      zu2=podb(jj+2,iandp)
      zv2=podb(jj+3,iandp)
      if ((zu1/=pindef).and.(zv1/=pindef).and. &
          (zu2/=pindef).and.(zv2/=pindef)) then
        if ( (zu1*zu1+zv1*zv1).gt.(zu2*zu2+zv2*zv2) ) then
!          ! wind 2 is closer to the analysis, i.e. best. Mark it
          if (iverb>2) print*,'select scat wind 2',jj,zu1,zv1,zu2,zv2
          podb(jj+2,idevt)=real(ibset(int(podb(jj+2,idevt)),31-10))
          podb(jj+3,idevt)=real(ibset(int(podb(jj+3,idevt)),31-10))

        else
!          ! wind 1 is closer to the analysis, i.e. best
          if (iverb>2) print*,'select scat wind 1',jj,zu1,zv1,zu2,zv2
          podb(jj  ,idevt)=real(ibset(int(podb(jj  ,idevt)),31-10))
          podb(jj+1,idevt)=real(ibset(int(podb(jj+1,idevt)),31-10))

        endif
      endif
      iskip=4
!   new case>=CY33: the closer wind is active ONLY, the others (1 or more) is(are) also flagged rejected
!   these can be a-priori not active too (to test in a next future)
!   that allows an infinity of likely solutions
    elseif ((podb(jj  ,idtyp)==125).and.(podb(jj+1,idtyp)==124)) then
      if (.not.btest(int(podb(jj  ,idsta)),31-30)) cycle
      if (btest(int(podb(jj  ,idsta)),31-28)) cycle
      podb(jj  ,idevt)=real(ibset(int(podb(jj  ,idevt)),31-10))
      podb(jj+1,idevt)=real(ibset(int(podb(jj+1,idevt)),31-10))
      iskip=2 ! skip to the 2 following bodies (u and v) (actually, optional)
    endif
  endif
enddo

end subroutine odbscatamb
 
