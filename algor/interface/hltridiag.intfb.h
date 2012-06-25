INTERFACE
subroutine hltridiag(knhor, knlev, kstart,&
 & kstop, pvarm, pa,&
 & pc , ptime, pct,&
 & psource, pvarp, pzb,&
 & pzy, pzom, pbet ) 
use parkind1 ,only : jpim ,jprb
integer(kind=jpim), intent(in) :: knhor
integer(kind=jpim), intent(in) :: knlev
integer(kind=jpim), intent(in) :: kstart
integer(kind=jpim), intent(in) :: kstop
real(kind=jprb) , intent(in) :: ptime
real(kind=jprb) , intent(in) :: pct
real(kind=jprb) , intent(in) :: pvarm(knhor,knlev)
real(kind=jprb) , intent(in) :: pa(knhor,knlev)
real(kind=jprb) , intent(in) :: pc(knhor,knlev)
real(kind=jprb) , intent(in) :: psource(knhor,knlev)
real(kind=jprb) , intent(out) :: pvarp(knhor,knlev)
real(kind=jprb) , intent(inout) :: pzb(knhor,knlev)
real(kind=jprb) , intent(inout) :: pzy(knhor,knlev)
real(kind=jprb) , intent(inout) :: pzom(knhor,knlev)
real(kind=jprb) , intent(inout) :: pbet(knhor)
end subroutine hltridiag
END INTERFACE
