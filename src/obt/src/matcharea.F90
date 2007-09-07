subroutine matcharea(carea,zn,zs,ze,zw,lfound)

  ! Utility to expand an area name into N,S,E,W boundaries.
  ! return lfound=.false. if not found in areaname table (module general)

use globvar
use general
implicit none
character (len=*), intent(in) :: carea
real, intent(out) :: zn,zs,ze,zw
logical, intent(out) :: lfound
integer jj,iarea

if (iverb>1) print*,'matcharea: try to match areaname=',carea
lfound=.false.
do jj=1,size(careaname)
  if (carea==careaname(jj)) then
    iarea=jj
    lfound=.true.
    exit
  endif
enddo
if (lfound) then
  zn=zlimareaN(jj)
  zs=zlimareaS(jj)
  ze=zlimareaE(jj)
  zw=zlimareaW(jj)
  if (iverb>1) print*,'matcharea: matched, jj,n,s,e,w=',jj,zn,zs,ze,zw
else
  if (iverb>1) print*,'matcharea: failed to match.'
endif

return
end

