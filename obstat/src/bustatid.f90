subroutine bustatid(zreptyp,zstatid,zacarid,zwmoblk,cstatid)

! try and decode a station ID string from BUFR. 
! Inspired from code by Drasko & Erik.

use globvar
use bufrvar
implicit none 
real, intent(in) :: zreptyp,zacarid,zwmoblk,zstatid
character(len=10), intent(out) :: cstatid
integer ireptyp,iblk,istid,ioffset,jj
!ioffset=(isec3(3)*ielem  ! only needed for multisubsets

cstatid='unknown'
if (zreptyp==rindef) return
ireptyp=nint(zreptyp)

! land synops, land pilots, profilers, land temp
if (any( (/1,3,91,95,96,101/)==ireptyp )) then
  if ((zstatid/=rindef).and.(zwmoblk/=rindef)) then
    iblk=nint(zwmoblk)
    istid=nint(zstatid)
    write(cstatid,'(3x,i5.5)') istid+iblk*1000
  endif

! dribus
elseif (ireptyp==21) then
  if (zstatid/=rindef) then
    istid=nint(zstatid)
    write(cstatid,'(3x,i5.5)') istid
  endif

! ships, bathys, pilot-ships, temp-ships, drops, mob temps, aireps
elseif (any( (/9,11,13,19,22,92,102,103,106,142,144,145/)==ireptyp )) then
  if (zstatid/=rindef) then
    cstatid=cEntries(nint(zstatid)/1000)(1:10)
  endif
endif

!remove non-ascii characters
do jj=1,len(cstatid)
  if ((iachar(cstatid(jj:jj))<iachar(' ')).or. &
      (iachar(cstatid(jj:jj))>iachar('~'))    ) cstatid(jj:jj)=' '
enddo
  
if (iverb>1) print*,'bustatid: ireptyp=',ireptyp,' cstatid=',cstatid
return
end
