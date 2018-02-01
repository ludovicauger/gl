subroutine winditem(lspeed,ldirec,lvector,itm,uobs,uitm,vobs,vitm,pitem)

  ! prepares a scalar item from wind vector information, as input to the
  ! statistics which will process it as any scalar.

use globvar
use obsdata
implicit none

logical, intent(in) :: lspeed,ldirec,lvector  ! select behaviour
integer, intent(in) :: itm                    ! item index
real, intent(in) :: uobs,uitm,vobs,vitm       ! obs and item values for u,v
real, intent(out) :: pitem                    ! output item

real speedobs,speedmodel,direcobs,direcmodel,zspeed,zdirec
integer iitmloc

iitmloc=ifbkloc(itm)
pitem=uitm   ! default=no processing

  ! for observed value or biascor, return speed or direction.

if ((iitmloc==idval).or.(iitmloc==ibcor) .or. (itm==80) .or. (itm==90)) then
  if ((uitm==rindef).or.(vitm==rindef)) then
    pitem=rindef
    return
  endif
  call uv2sd(uitm,vitm,zspeed,zdirec)
  if (ldirec) then
    pitem=zdirec
  else
    pitem=zspeed
  endif

  !  treatment for all departure data (obs-model)
elseif ((iitmloc==ifgdp).or.(iitmloc==iandp).or.(iitmloc==il1dp).or. &
        (iitmloc==ih1dp).or. (iitmloc==il2dp).or.(iitmloc==iubfg) .or.&
        any(iitmloc==ifcdp)) then
  if ((uitm==rindef).or.(vitm==rindef)) then
    pitem=rindef
    return
  endif

  if (lspeed .or. ldirec) then      ! return the departure of speed or direction
    if ((uobs==rindef).or.(vobs==rindef)) then
       if (.not.(odbfiletype=='MFB' .or. odbfiletype=='OFB')) &
         call abor1('error winditem: wind obs is undefined')
      pitem=rindef
    else
     call uv2sd(uobs,vobs,speedobs,direcobs)
     call uv2sd(uobs-uitm,vobs-vitm,speedmodel,direcmodel)
     if (lspeed) then
       pitem=speedobs-speedmodel
     else
       pitem=mod(direcobs-direcmodel+180.+360.,360.)-180.
     endif
    endif

  elseif (lvector) then ! return the speed of the vector departure
    pitem=sqrt(uitm**2+vitm**2)

  endif
endif

return
end
