subroutine winditem(lspeed,lvector,itm,uobs,uitm,vobs,vitm,pitem)

  ! prepares a scalar item from wind vector information, as input to the
  ! statistics which will process it as any scalar.

use globvar
use obsdata
implicit none

logical, intent(in) :: lspeed,lvector  ! select behaviour
integer, intent(in) :: itm             ! item index
real, intent(in) :: uobs,uitm,vobs,vitm  ! obs and item values for u,v
real, intent(out) :: pitem             ! output item

real speedobs,speedmodel
integer iitmloc

iitmloc=ifbkloc(itm)
pitem=uitm   ! default=no processing

  ! for observed value or biascor, return speed.

if ((iitmloc==idval).or.(iitmloc==ibcor)) then
  if ((uitm==rindef).or.(vitm==rindef)) then
    pitem=rindef
    return
  endif
  pitem=sqrt(uitm**2+vitm**2)

  !  treatment for all departure data (obs-model)
elseif ((iitmloc==ifgdp).or.(iitmloc==iandp).or.(iitmloc==il1dp).or. &
        (iitmloc==ih1dp).or. (iitmloc==il2dp).or.(iitmloc==iubfg)) then
  if ((uitm==rindef).or.(vitm==rindef)) then
    pitem=rindef
    return
  endif

  if (lspeed) then      ! return the departure of speed
    if ((uobs==rindef).or.(vobs==rindef)) &
      call abor1('error winditem: wind obs is undefined')
    speedobs=sqrt(uobs**2+vobs**2)
    speedmodel=sqrt( (uobs-uitm)**2 + (vobs-vitm)**2 )
    pitem=speedobs-speedmodel

  elseif (lvector) then ! return the speed of the vector departure
    pitem=sqrt(uitm**2+vitm**2)

  endif
endif

return
end
