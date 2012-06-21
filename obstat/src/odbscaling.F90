subroutine odbscaling(podb,kfbkdim,kcols,pindef)

!     Rescale ODB variables to they agree with BUFR definitions

use obsdata

! Convert relative humidity from fraction to percentage
implicit none

integer,      intent(in)    :: kfbkdim,kcols
real(kind=8), intent(inout) :: podb(kfbkdim,0:kcols)
real,         intent(in)    :: pindef

! Local variables

real zgravity,zindef
integer jj

if (pindef>0.) call abor1('odbscaling: rindef expected negative')

! To avoid single/double precision rounding error related mistakes

zindef=pindef*.99

zgravity=9.8065

do jj=1,kfbkdim

  if (podb(jj,idtyp)==1.or.podb(jj,idtyp)==57) then

    ! Convert geopotential to geopotential metre  ( divide by g)

    if (podb(jj,ifgdp)>=zindef) podb(jj,ifgdp)=podb(jj,ifgdp)/zgravity
    if (podb(jj,iandp)>=zindef) podb(jj,iandp)=podb(jj,iandp)/zgravity
    if (podb(jj,idval)>=zindef) podb(jj,idval)=podb(jj,idval)/zgravity
    if (podb(jj,iober)>=zindef) podb(jj,iober)=podb(jj,iober)/zgravity
    if (podb(jj,ifger)>=zindef) podb(jj,ifger)=podb(jj,ifger)/zgravity
    if (podb(jj,il1dp)>=zindef) podb(jj,il1dp)=podb(jj,il1dp)/zgravity
    if (podb(jj,ih1dp)>=zindef) podb(jj,ih1dp)=podb(jj,ih1dp)/zgravity
    if (podb(jj,il2dp)>=zindef) podb(jj,il2dp)=podb(jj,il2dp)/zgravity
    if (podb(jj,ibcor)>=zindef) podb(jj,ibcor)=podb(jj,ibcor)/zgravity

  elseif (podb(jj,idtyp)==29.or.podb(jj,idtyp)==58) then

    ! Convert relative humidity % to fraction

    if (podb(jj,ifgdp)>=zindef) podb(jj,ifgdp)=podb(jj,ifgdp)*100.
    if (podb(jj,iandp)>=zindef) podb(jj,iandp)=podb(jj,iandp)*100.
    if (podb(jj,idval)>=zindef) podb(jj,idval)=podb(jj,idval)*100.
    if (podb(jj,iober)>=zindef) podb(jj,iober)=podb(jj,iober)*100.
    if (podb(jj,ifger)>=zindef) podb(jj,ifger)=podb(jj,ifger)*100.
    if (podb(jj,il1dp)>=zindef) podb(jj,il1dp)=podb(jj,il1dp)*100.
    if (podb(jj,ih1dp)>=zindef) podb(jj,ih1dp)=podb(jj,ih1dp)*100.
    if (podb(jj,il2dp)>=zindef) podb(jj,il2dp)=podb(jj,il2dp)*100.
    if (podb(jj,ibcor)>=zindef) podb(jj,ibcor)=podb(jj,ibcor)*100.

  endif

enddo

end
 
