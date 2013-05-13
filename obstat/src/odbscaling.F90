subroutine odbscaling(podb,kfbkdim,kcols,kindata,pindef)

!     Rescale ODB variables to they agree with BUFR definitions

use obsdata
use globvar
use bufrcodes

! Convert relative humidity from fraction to percentage
implicit none

integer,      intent(in)    :: kfbkdim,kcols,kindata
real(kind=8), intent(inout) :: podb(kfbkdim,0:kcols)
real,         intent(in)    :: pindef

! Local variables

real zindef,zmult
integer jj, itype, irt, ii

if (pindef>0.) call abor1('odbscaling: rindef expected negative')

! To avoid single/double precision rounding error related mistakes

zindef=pindef*.99


do jj=1,kindata

  itype=podb(jj,idtyp)

  if ( irtyp /= nindef ) then
     irt=podb(jj,irtyp)
  elseif ( ireporttype /= nindef ) then
   loopreport: do ii=1, size(iireporttype)
    if ( podb(jj,ireporttype) == iireporttype(ii) ) then
      irt=reporttype_codetype(ii)
      exit loopreport
    endif
   enddo loopreport
  endif

  if (irt ==250) then

    if (podb(jj,ifgdp)>= -zindef) podb(jj,ifgdp)=-podb(jj,ifgdp)  ! Temporary fix for GPS
    if (podb(jj,iandp)>= -zindef) podb(jj,iandp)=-podb(jj,iandp)  ! Temporary fix for GPS
    if (ifcdp1 /= nindef)  then
       if (podb(jj,ifcdp1)>= -zindef) podb(jj,ifcdp1)=-podb(jj,ifcdp1) 
    endif
    if (ifcdp2 /= nindef) then
       if (podb(jj,ifcdp2) >= -zindef) podb(jj,ifcdp2)=-podb(jj,ifcdp2) 
    endif
  endif

  if (itype==1.or.itype==57) then
    ! Convert geopotential to geopotential metre  ( divide by g)
    zmult=1./9.8065
  elseif (itype==29.or.itype==58) then
    ! Convert relative humidity % to fraction
    zmult=100.
  elseif (itype==185 .or. itype==206) then
    ! Convert ozone from kg/m2 to Dobson units (DU)
    zmult=46696.
  elseif (itype==181) then
    ! NO2 measurements multiplied by 1308900   ( 1015 molecules/cm2)
    zmult=1308900.
  elseif (itype==182) then
    ! Convert SO2 from kg/m2 to Dobson units (DU)
    zmult=35093.
  elseif (itype==183) then
    ! CO measurements multiplied by 2150   ( 1018 molecules/cm2)
    zmult=2150.
  elseif (itype==184) then
    ! HCHO (Formaldehyde) measurements multiplied by 2004008. (1015 molec/cm2)
    zmult=2004008.
  elseif (itype==193 .or. itype==222) then
    ! Back scatter aerosol measurements multiplied by 1,000,000.0
    zmult=10000000.
  elseif (itype==186) then
    ! CO2  measurements multiplied by 1,000,000
    zmult=1000000.
  elseif (itype==188) then
    ! CH4  measurements multiplied by 1,000,000,000
    zmult=1000000000.
  elseif (irt==250) then
    ! GPS measurements multiplied by 1000000.
    zmult=1000000.
  endif



  if (any(itype==(/1,29,57,58,181,182,183,184,185,186,188,206,193,222/)) .or. irt==250) then
    if (podb(jj,ifgdp)>=zindef) podb(jj,ifgdp)=podb(jj,ifgdp)*zmult
    if (podb(jj,iandp)>=zindef) podb(jj,iandp)=podb(jj,iandp)*zmult
    if (podb(jj,idval)>=zindef) podb(jj,idval)=podb(jj,idval)*zmult
    if (podb(jj,iober)>=zindef) podb(jj,iober)=podb(jj,iober)*zmult
    if (podb(jj,ifger)>=zindef) podb(jj,ifger)=podb(jj,ifger)*zmult
    if (.not.(lslimsql.or.lera40 .or. il1dp==nindef .or. ih1dp==nindef .or. il2dp==nindef)) then
      if (podb(jj,il1dp)>=zindef) podb(jj,il1dp)=podb(jj,il1dp)*zmult
      if (podb(jj,ih1dp)>=zindef) podb(jj,ih1dp)=podb(jj,ih1dp)*zmult
      if (podb(jj,il2dp)>=zindef) podb(jj,il2dp)=podb(jj,il2dp)*zmult
    endif
    if (ibcor /= nindef) then
     if (podb(jj,ibcor)>=zindef) podb(jj,ibcor)=podb(jj,ibcor)*zmult
    endif
    if (ibcctrl/=nindef) then
     if (podb(jj,ibcctrl)>=zindef) podb(jj,ibcctrl)=podb(jj,ibcctrl)*zmult
    endif
    if (ifcdp1 /= nindef) then
      if (podb(jj,ifcdp1)>=zindef) podb(jj,ifcdp1)=podb(jj,ifcdp1)*zmult
    endif
    if (ifcdp2 /= nindef) then
      if (podb(jj,ifcdp2)>=zindef) podb(jj,ifcdp2)=podb(jj,ifcdp2)*zmult
    endif
  endif
enddo

end
 
