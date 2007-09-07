subroutine odbscaling(podb,kfbkdim,kcols,kindata,pindef)

!     Rescale ODB variables to they agree with BUFR definitions

use obsdata
use globvar

! Convert relative humidity from fraction to percentage
implicit none

integer,      intent(in)    :: kfbkdim,kcols,kindata
real(kind=8), intent(inout) :: podb(kfbkdim,0:kcols)
real,         intent(in)    :: pindef

! Local variables

real zgravity,zindef,zmult
integer jj

if (pindef>0.) call abor1('odbscaling: rindef expected negative')

! To avoid single/double precision rounding error related mistakes

zindef=pindef*.99

zgravity=9.8065

do jj=1,kindata

  if (podb(jj,idtyp)==1.or.podb(jj,idtyp)==57) then

    ! Convert geopotential to geopotential metre  ( divide by g)

    if (podb(jj,ifgdp)>=zindef) podb(jj,ifgdp)=podb(jj,ifgdp)/zgravity
    if (podb(jj,iandp)>=zindef) podb(jj,iandp)=podb(jj,iandp)/zgravity
    if (podb(jj,idval)>=zindef) podb(jj,idval)=podb(jj,idval)/zgravity
    if (podb(jj,iober)>=zindef) podb(jj,iober)=podb(jj,iober)/zgravity
    if (podb(jj,ifger)>=zindef) podb(jj,ifger)=podb(jj,ifger)/zgravity
    if (.not.(lslimsql.or.lera40)) then
      if (podb(jj,il1dp)>=zindef) podb(jj,il1dp)=podb(jj,il1dp)/zgravity
      if (podb(jj,ih1dp)>=zindef) podb(jj,ih1dp)=podb(jj,ih1dp)/zgravity
      if (podb(jj,il2dp)>=zindef) podb(jj,il2dp)=podb(jj,il2dp)/zgravity
    endif
    if (podb(jj,ibcor)>=zindef) podb(jj,ibcor)=podb(jj,ibcor)/zgravity

  elseif (podb(jj,idtyp)==29.or.podb(jj,idtyp)==58) then

    ! Convert relative humidity % to fraction

    zmult=100.
    if (podb(jj,ifgdp)>=zindef) podb(jj,ifgdp)=podb(jj,ifgdp)*zmult
    if (podb(jj,iandp)>=zindef) podb(jj,iandp)=podb(jj,iandp)*zmult
    if (podb(jj,idval)>=zindef) podb(jj,idval)=podb(jj,idval)*zmult
    if (podb(jj,iober)>=zindef) podb(jj,iober)=podb(jj,iober)*zmult
    if (podb(jj,ifger)>=zindef) podb(jj,ifger)=podb(jj,ifger)*zmult
    if (.not.(lslimsql.or.lera40)) then
      if (podb(jj,il1dp)>=zindef) podb(jj,il1dp)=podb(jj,il1dp)*zmult
      if (podb(jj,ih1dp)>=zindef) podb(jj,ih1dp)=podb(jj,ih1dp)*zmult
      if (podb(jj,il2dp)>=zindef) podb(jj,il2dp)=podb(jj,il2dp)*zmult
    endif
    if (podb(jj,ibcor)>=zindef) podb(jj,ibcor)=podb(jj,ibcor)*zmult

  elseif (podb(jj,irtyp)==250) then

    ! GPS measurements multiplied by 1000000.

    if (podb(jj,ifgdp)>= -zindef) podb(jj,ifgdp)=-podb(jj,ifgdp)  ! Temporary fix for GPS
    if (podb(jj,iandp)>= -zindef) podb(jj,iandp)=-podb(jj,iandp)  ! Temporary fix for GPS
    zmult=1000000.
    if (podb(jj,ifgdp)>=zindef) podb(jj,ifgdp)=podb(jj,ifgdp)*zmult
    if (podb(jj,iandp)>=zindef) podb(jj,iandp)=podb(jj,iandp)*zmult
    if (podb(jj,idval)>=zindef) podb(jj,idval)=podb(jj,idval)*zmult
    if (podb(jj,iober)>=zindef) podb(jj,iober)=podb(jj,iober)*zmult
    if (podb(jj,ifger)>=zindef) podb(jj,ifger)=podb(jj,ifger)*zmult
    if (.not.(lslimsql.or.lera40)) then
      if (podb(jj,il1dp)>=zindef) podb(jj,il1dp)=podb(jj,il1dp)*zmult
      if (podb(jj,ih1dp)>=zindef) podb(jj,ih1dp)=podb(jj,ih1dp)*zmult
      if (podb(jj,il2dp)>=zindef) podb(jj,il2dp)=podb(jj,il2dp)*zmult
    endif
    if (podb(jj,ibcor)>=zindef) podb(jj,ibcor)=podb(jj,ibcor)*zmult

  endif

enddo

end
 
