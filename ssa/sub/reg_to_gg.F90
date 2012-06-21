subroutine reg_to_gg

!**   SUBROUTINE REG_TO_GG

!     M.Hamrud   ECMWF     10/10/98

!**   PURPOSE
!     -------

!        To read input data on regular grids and convert to gaussian
!        Also performs timeinterpolation of climates
   
!**   INTERFACE
!     ---------

!        CALL REG_TO_GG

!        REG_TO_GG is called from INISST

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!     REG2GG - interpolation routine
!     GRIB_OPEN,GRIB_WRITE,GRIB_CLOSE (from ifsaux)
!     PBOPEN,PBSIZE,PBGRIB,GRIBEX     (from emoslib)

!**   INTERNAL ROUTINES
!     -----------------
!     INPUT
!     OUTPUT
!     TIME_INTERPOLATION

!     HISTORY
!     -------
!------------------------------------------------------------------------------

#include "tsmbkind.h"

use parobs   ,only : jp_intlen
use yomssa    ,only : cnmexp,ngrib_encode_bits,model_id,nanclass,&
 & nantype,nandat,c_fg_fields
use comres    ,only : ndgl,nloen
use yomfields ,only : nlen_one_field
use yomarrays ,only : alat
use yomiod    ,only : nout,nstderr
use yomsst    ,only : lsstnmc,nmcdate,nmcgrid,licenmc
use comphy    ,only : r_rkelvn
implicit none
! === END OF INTERFACE BLOCK ===



character(len=80) clname
INTEGER_M ipack_factor,ilons,ilats,igrid_type,iregular
INTEGER_M imodel,icode,idate,itime,inum_fields,iclass,itype,iexpid,idate_int
INTEGER_M icd,iret,iymd2cd,icd2ymd
REAL_B zlat1,zlon1,zdlon,zdlat
REAL_B zgg(nlen_one_field)
REAL_B,allocatable :: zregf(:,:,:),zclim(:,:)
!------------------------------------------------------------------------------

!    1.0 Read and interpolate NMC sst
!    --------------------------------
  
!    1.1 Input

if (lsstnmc ) then
  clname='cfnmc'
  write(nout,*) 'Reading NMC SST from file ',trim(clname)

  call input(1)
  nmcdate = idate-19000000
  write(nout,*) 'reg_to_gg : idate=',idate,'nmcdate=',nmcdate 
  if(zdlon == 2.0) then
    nmcgrid = 2
  else
    nmcgrid = 1
  endif

!    1.2 Horisontal intrpolation

  call reg2gg(zregf(1,1,1),ilons,ilats,zlat1,zlon1,zdlat,zdlon,&
   & zgg,nlen_one_field,ndgl,nloen(1),alat(1))

  deallocate(zregf)

!    1.3 Output
  clname='sst_nmc_gg'
  
  call output
endif

!------------------------------------------------------------------------------

!    2.0 Read and interpolate proxy sst climate
!    ------------------------------------------

clname='sst_clim'

write(nout,*) 'Reading proxy SST climate from file ',trim(clname)
call input(12)

! As now proper SST climate is available for lakes (climate is not used where
! NMC SST analysis is available) a 2m temp climate is used instead). Because
! water temparatures change more slowly than air theis climate is lagged by
! one month

icd = iymd2cd(nandat,iret)
icd = icd - 30
idate_int = icd2ymd(icd,iret)
write(nout,*) 'Climate interpolated to ',idate_int
call time_interpolation

call reg2gg(zclim,ilons,ilats,zlat1,zlon1,zdlat,zdlon,&
 & zgg,nlen_one_field,ndgl,nloen(1),alat(1))
deallocate(zclim)

!    2.3 Output
clname='sst_clim_gg'

call output

!------------------------------------------------------------------------------

!    3.0 Read and interpolate ice climate
!    ------------------------------------


clname='sic_clim'

write(nout,*) 'Reading ICE climate from file ',trim(clname)
call input(12)

idate_int = nandat
write(nout,*) 'Climate interpolated to ',idate_int
call time_interpolation

call reg2gg(zclim,ilons,ilats,zlat1,zlon1,zdlat,zdlon,&
 & zgg,nlen_one_field,ndgl,nloen(1),alat(1))
deallocate(zclim)

!    3.3 Output
clname='sic_clim_gg'
icode=31

call output

!------------------------------------------------------------------------------

!    4.0 Read and interpolate NMC ice
!    --------------------------------
  
!    4.1 Input

if (licenmc ) then
  clname='icenmc'
  write(nout,*) 'Reading NMC ICE from file ',trim(clname)

  call input(1)
  write(nout,*) 'reg_to_gg : idate=',idate

!    4.2 Horisontal intrpolation

  call reg2gg(zregf(1,1,1),ilons,ilats,zlat1,zlon1,zdlat,zdlon,&
   & zgg,nlen_one_field,ndgl,nloen(1),alat(1))

  deallocate(zregf)

!    4.3 Output
  clname='ice_nmc_gg'
  
  call output
endif

!------------------------------------------------------------------------------

return

contains
!==============================================================================

!------------------------------------------------------------------------------
subroutine output
implicit none
INTEGER_M i_unit,iret
INTEGER_M, parameter :: info_len = 22
INTEGER_M  info(info_len)
REAL_B zdum(nlen_one_field)
INTEGER_M  ibuflen, ibuflen_size,itimeperiod

call GRIB_OPEN(i_unit, clname, 'wB', info, 0, iret)

inum_fields = 1
iclass = 01
itype = 01
iexpid = 0
itimeperiod = 0
call GRIB_WRITE(i_unit,&
     &zgg, nlen_one_field, inum_fields,&
     &icode, idate, itime,&
     &iclass, itype, iexpid,&
     &Ngrib_encode_bits, imodel,&
     &itimeperiod,&
     &iret)
call GRIB_CLOSE(i_unit, iret)
end subroutine output

!------------------------------------------------------------------------------

subroutine input(kfields)
implicit none
INTEGER_M,intent(in) :: kfields
INTEGER_M iunit,iret,ilen,iword,igrib_len,jf
INTEGER_M,allocatable :: igrib(:)
INTEGER_M, parameter :: jpni = 4096
INTEGER_M isec0(2),isec1(jpni),isec2(jpni),isec3(2),isec4(jpni)
REAL_B zsec2(jpni),zsec3(2)
REAL_B,allocatable :: zsec4(:)

call pbopen(iunit,clname,'r',iret)
if(iret /= 0) then
  write(nstderr,*)'reg_to_gg: pbopen could not open file ',trim(clname)
  call endrun
endif
do jf=1,kfields
  call pbsize(iunit,iret)
  if(iret == -2) then
    write(nstderr,*)'reg_to_gg: pbsize returns ',iret
    call endrun
  else
    igrib_len = iret
    allocate(igrib(igrib_len/jp_intlen+1))
    igrib_len = size(igrib)*jp_intlen
  endif
  call pbgrib(iunit,igrib,igrib_len,ilen,iret)
  if(iret /= 0) then
    write(nstderr,*)'reg_to_gg: pbgrib returns ',iret
    call endrun
  endif
  ipack_factor = 8
  allocate(zsec4(ipack_factor * size(igrib)))
  call GRIBEX(isec0, isec1,isec2, zsec2,isec3, zsec3,isec4,zsec4,size(zsec4),&
   & igrib,ilen,iword,'D',iret)
  if(iret > 0) then
    write(nstderr,*)'reg_to_gg: gribex returns ',iret
    call endrun
  endif
  deallocate(igrib)

  imodel = isec1(3)
  icode  = isec1(6)
  idate  = (isec1(21)-1)*10**6+isec1(10)*10**4+isec1(11)*10**2+isec1(12)
  itime  = 100*isec1(13)*isec1(14)
  igrid_type = isec2(1)
  ilons = isec2(2)
  ilats = isec2(3)
  zlat1 = isec2(4)/1000._JPRB
  zlon1 = isec2(5)/1000._JPRB
  zdlon = isec2(9)/1000._JPRB
  zdlat = isec2(10)/1000._JPRB
  iregular  = isec2(17)
  if(.not.(igrid_type == 4 .or. iregular == 0)) then
    write(nstderr,*)'reg_to_gg: igrid_type= ',igrid_type,' iregular=',iregular
    call endrun
  endif
  if(jf == 1) then
    allocate(zregf(ilons,ilats,kfields))
  endif
  zregf(:,:,jf) = reshape(zsec4,shape(zregf(:,:,jf)))
  deallocate(zsec4)
enddo
call pbclose(iunit,iret)

end subroutine input
!------------------------------------------------------------------------------
subroutine time_interpolation
INTEGER_M imm,idd,id,imm9,imm1 
allocate(zclim(ilons,ilats))
imm = mod(idate_int,10000)/100
idd = mod(idate_int,1000000)
id = min(idd,30)
imm9 = imm-1;if(imm9==0) imm9=12
imm1 = imm+1;if(imm1==13) imm1=1

if (idd<=14) then
  zclim(:,:) = ((15+id)*zregf(:,:,imm)+(15-id)*zregf(:,:,imm9))/30._JPRB
else
  zclim(:,:) = ((45-id)*zregf(:,:,imm)+(id-15)*zregf(:,:,imm1))/30._JPRB
endif
deallocate(zregf)
end subroutine time_interpolation 
!------------------------------------------------------------------------------

end subroutine reg_to_gg
