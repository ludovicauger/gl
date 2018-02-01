! -- Field definitions for the radiation scheme driver --
!
! Life will be simpler when this can be an object that inherits from
! the base "field_definition" class
module raddrv_definitions

use parkind1, only: jpim, jprb
use field_definitions_base, only: set_fvar, type_fvar, field_access_base, field_metadata_base

implicit none

type, extends(field_access_base) :: rfield_access

  real(kind=jprb), pointer :: land(:) => null()
  real(kind=jprb), pointer :: mu0m(:) => null()
  real(kind=jprb), pointer :: albd(:,:) => null()
  real(kind=jprb), pointer :: albp(:,:) => null()
  real(kind=jprb), pointer :: ccnl(:) => null()
  real(kind=jprb), pointer :: ccno(:) => null()
  real(kind=jprb), pointer :: neb(:,:) => null()
  real(kind=jprb), pointer :: rai(:,:) => null()
  real(kind=jprb), pointer :: qsat(:,:) => null()
  real(kind=jprb), pointer :: emir(:) => null()
  real(kind=jprb), pointer :: emiw(:) => null()
  real(kind=jprb), pointer :: emit(:) => null()
  real(kind=jprb), pointer :: frso(:,:) => null()
  real(kind=jprb), pointer :: frth(:,:) => null()
  real(kind=jprb), pointer :: frsoc(:,:) => null()
  real(kind=jprb), pointer :: frthc(:,:) => null()
  real(kind=jprb), pointer :: th(:,:) => null()
  real(kind=jprb), pointer :: vremtd(:,:) => null()
  real(kind=jprb), pointer :: vremtu(:,:) => null()
  real(kind=jprb), pointer :: vrtrsw(:,:) => null()
  real(kind=jprb), pointer :: vrtrsc(:,:) => null()
  real(kind=jprb), pointer :: vremtc(:,:) => null()
  real(kind=jprb), pointer :: trsod(:) => null()
  real(kind=jprb), pointer :: trsodc(:) => null()
  real(kind=jprb), pointer :: trtedc(:) => null()
  real(kind=jprb), pointer :: sudu(:) => null()
  real(kind=jprb), pointer :: uvdf(:) => null()
  real(kind=jprb), pointer :: parf(:) => null()
  real(kind=jprb), pointer :: parcf(:) => null()
  real(kind=jprb), pointer :: tincf(:) => null()
  real(kind=jprb), pointer :: fdir(:) => null()
  real(kind=jprb), pointer :: cdir(:) => null()
  real(kind=jprb), pointer :: qo3(:,:) => null()
  real(kind=jprb), pointer :: aer(:,:) => null()
  real(kind=jprb), pointer :: ghg(:,:) => null()

  contains

  procedure :: field_map_storage => rfield_map_storage

end type

type, extends(field_metadata_base) :: raddrv_metadata

  contains

  procedure :: field_set_metadata => raddrv_set_metadata

end type

type type_rfield_id
  integer(kind=jpim) :: land, mu0m, albd, albp, ccnl, ccno, &
    & neb, rai, qsat, emir, emiw, emit, &  
    & frso, frth, frsoc, frthc, th, vremtd, vremtu, vrtrsw, vrtrsc, vremtc, &
    & trsod, trsodc, trtedc, sudu, uvdf, parf, parcf, tincf, &
    & fdir, cdir, qo3, aer, ghg
end type

type(type_rfield_id), parameter :: rid=type_rfield_id(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,&
  & 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35)

type(raddrv_metadata) :: raddrv_field_metadata

! 2nd dimension types
integer, parameter :: rd2none = 0 ! no second dimension
integer, parameter :: rd2full = 1 ! full model levels
integer, parameter :: rd2half = 2 ! half model levels
integer, parameter :: rd2tsw  = 3 ! NTSW SW intervals
integer, parameter :: rd2flux = 4 ! 2 fluxes
integer, parameter :: nleveltypes_raddrv = 4

#ifndef FIELD_MOD_TEST
#include "abor1.intfb.h"
#endif

contains

subroutine raddrv_set_metadata(this, metadata, kleveltypes)
class(raddrv_metadata),   intent(in)    :: this
type(type_fvar), allocatable, intent(inout) :: metadata(:)
integer(kind=jpim),       intent(  out) :: kleveltypes

kleveltypes = nleveltypes_raddrv

allocate(metadata(35)) 

call set_fvar(metadata,rid%land,'land',1,rd2none,'radiation land-sea mask')
call set_fvar(metadata,rid%mu0m,'mu0m',1,rd2none,'solar angle (between radiation steps)')
call set_fvar(metadata,rid%albd,'albd',2,rd2tsw,'diffuse albedo in the ntsw sw intervals')
call set_fvar(metadata,rid%albp,'albp',2,rd2tsw,'parallel albedo in the ntsw sw intervals')
call set_fvar(metadata,rid%ccnl,'ccnl',1,rd2none,'ccn concentration over land')
call set_fvar(metadata,rid%ccno,'ccno',1,rd2none,'ccn concentration over ocean')
call set_fvar(metadata,rid%neb,'neb',2,rd2full,'fractional cloudiness for radiation')
call set_fvar(metadata,rid%rai,'rai',2,rd2full,'rain rate for radiation')
call set_fvar(metadata,rid%qsat,'qsat',2,rd2full,'specific humidity at saturation')
call set_fvar(metadata,rid%emir,'emir',1,rd2none,'model surface longwave emissivity outside lw window')
call set_fvar(metadata,rid%emiw,'emiw',1,rd2none,'model surface longwave window emissivity')
call set_fvar(metadata,rid%emit,'emit',1,rd2none,'model surface longwave total emissivity')
call set_fvar(metadata,rid%frso,'frso',2,rd2half,'shortwave radiative flux')
call set_fvar(metadata,rid%frth,'frth',2,rd2half,'longwave radiative flux')
call set_fvar(metadata,rid%frsoc,'frsoc',2,rd2flux,'shortwave clear sky radiative flux')
call set_fvar(metadata,rid%frthc,'frthc',2,rd2flux,'longwave clear sky radiative flux')
call set_fvar(metadata,rid%th,'th',2,rd2half,'half level temperature')
call set_fvar(metadata,rid%vremtd,'vremtd',2,rd2half,'total downward longwave emissivity (emtd)')
call set_fvar(metadata,rid%vremtu,'vremtu',2,rd2half,'total upward   longwave emissivity (emtu)')
call set_fvar(metadata,rid%vrtrsw,'vrtrsw',2,rd2half,'total shortwave transmissivity (ptrso)')
call set_fvar(metadata,rid%vrtrsc,'vrtrsc',2,rd2half,'clear-sky shortwave transmissivity (ptrsc)')
call set_fvar(metadata,rid%vremtc,'vremtc',2,rd2half,'clear-sky net longwave emissivity  (emtc)')
call set_fvar(metadata,rid%trsod,'trsod',1,rd2none,'surface downward sw radiation')
call set_fvar(metadata,rid%trsodc,'trsodc',1,rd2none,'clear sky surface downward sw radiation') 
call set_fvar(metadata,rid%trtedc,'trtedc',1,rd2none,'clear sky surface downward lw radiation')
call set_fvar(metadata,rid%sudu,'sudu',1,rd2none,'?')
call set_fvar(metadata,rid%uvdf,'uvdf',1,rd2none,'?')
call set_fvar(metadata,rid%parf,'parf',1,rd2none,'?')
call set_fvar(metadata,rid%parcf,'parcf',1,rd2none,'?')
call set_fvar(metadata,rid%tincf,'tincf',1,rd2none,'?')
call set_fvar(metadata,rid%fdir,'fdir',1,rd2none,'?')
call set_fvar(metadata,rid%cdir,'cdir',1,rd2none,'?')
call set_fvar(metadata,rid%qo3,'qo3',2,rd2full,'meteo-france physics package ozone mixing ratio (mass)')
call set_fvar(metadata,rid%aer,'aer',2,rd2full,'meteo-france physics package') ! NFTBC AJG
call set_fvar(metadata,rid%ghg,'ghg',2,rd2full,'meteo-france physics package') ! NFTBC AJG

end subroutine

! -------------------------------------------------
! Pointer mapping for the access type
! -------------------------------------------------
subroutine rfield_map_storage(this, kid, storage_1d, storage_2d, storage_3d, ld_nullify)

class(rfield_access),              intent(inout) :: this
integer(kind=jpim),                intent(in)    :: kid
real(kind=jprb), optional, target, intent(in)    :: storage_1d(:), storage_2d(:,:), storage_3d(:,:,:)
logical, optional,                 intent(in)    :: ld_nullify 

logical :: ll_nullify
real(kind=jprb), pointer :: p1d(:), p2d(:,:)

ll_nullify = .false.
if (present(ld_nullify)) ll_nullify = ld_nullify

if(ll_nullify) then
  p1d=>null()
  p2d=>null()
else
  if(present(storage_1d)) p1d => storage_1d
  if(present(storage_2d)) p2d => storage_2d
endif

! Field name mapping (F6)
select case(kid)

case(rid%land)
  this%land => p1d
case(rid%mu0m)
  this%mu0m => p1d
case(rid%albd)
  this%albd => p2d
case(rid%albp)
  this%albp => p2d
case(rid%ccnl)
  this%ccnl => p1d
case(rid%ccno)
  this%ccno => p1d
case(rid%neb)
  this%neb => p2d
case(rid%rai)
  this%rai => p2d
case(rid%qsat)
  this%qsat => p2d
case(rid%emir)
  this%emir => p1d
case(rid%emiw)
  this%emiw => p1d
case(rid%emit)
  this%emit => p1d
case(rid%frso)
  this%frso => p2d
case(rid%frth)
  this%frth => p2d
case(rid%frsoc)
  this%frsoc => p2d
case(rid%frthc)
  this%frthc => p2d
case(rid%th)
  this%th => p2d
case(rid%vremtd)
  this%vremtd => p2d
case(rid%vremtu)
  this%vremtu => p2d
case(rid%vrtrsw)
  this%vrtrsw => p2d
case(rid%vrtrsc)
  this%vrtrsc => p2d
case(rid%vremtc)
  this%vremtc => p2d
case(rid%trsod)
  this%trsod => p1d
case(rid%trsodc)
  this%trsodc => p1d
case(rid%trtedc)
  this%trtedc => p1d
case(rid%sudu)
  this%sudu => p1d
case(rid%uvdf)
  this%uvdf => p1d
case(rid%parf)
  this%parf => p1d
case(rid%parcf)
  this%parcf => p1d
case(rid%tincf)
  this%tincf => p1d
case(rid%fdir)
  this%fdir => p1d
case(rid%cdir)
  this%cdir => p1d
case(rid%qo3)
  this%qo3 => p2d
case(rid%aer)
  this%aer => p2d
case(rid%ghg)
  this%ghg => p2d

case default

  call abor1('Missing variable in pointer mapping case statement')

end select

end subroutine

end module raddrv_definitions
