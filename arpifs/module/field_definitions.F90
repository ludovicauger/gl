! -- Field definitions - prototype AJG 24/10/2012 --
!
! This module contains all the field-specific information, e.g.
! names, dimensions, ID number, attributes, field classes. 
! There are a number of tedious but undemanding steps 
! required to add a new field:
!
!   (F1) Create a pointer in the field_access type
!   (F2) Add a field ID name...
!   (F3) ... and number (in sequence)
!   (F4) Put the field in any appropriate "classes" (field_class.F90)
!   (F5) Increment the total number of model fields
!   (F6) Fill in other details (e.g. name as a string, dimensions, GRIB code?)
!   (F7) Set up the mapping from a field ID to the named pointer in field_access

! If a new model field is required, this should be the only place 
! that needs to be changed. Hopefully the tedious stuff can be eliminated
! by auto-generating this file in the future (e.g. from a central database of 
! model fields in xml)

! Problem 1: what about multi-dimension GOM fields, i.e. GHG, GRG, AERO, PHYS?
! Ideally these should be replaced by individual fields, which can be grouped in a "class"

! Problem 2: what about GOM-only "fake" fields like ul, vl, tl, ql? Ideally, GOM should do
! vertical interpolation or sub-sampling to a smaller number of model levels, thus removing the
! need for ul, vl, etc. (but it should be possible for GOM to create and use fields for itself
! if necessary).

! Problem 3: 2D and 3D canari model error fields used by GOM

module field_definitions

use field_definitions_base, only: set_fvar, type_fvar, field_access_base, field_metadata_base
use parkind1, only: jpim, jprb
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RV, RCPV, RCW, RCS
USE YOM_GRIB_CODES

implicit none
public

! This type is to allow "named" and "shaped" user access to fields. (F1)
type, extends(field_access_base) :: field_access

  ! GMV
  real(kind=jprb), pointer :: u(:,:) => null()
  real(kind=jprb), pointer :: v(:,:) => null()
  real(kind=jprb), pointer :: div(:,:) => null()
  real(kind=jprb), pointer :: vor(:,:) => null()
  real(kind=jprb), pointer :: t(:,:) => null()
  real(kind=jprb), pointer :: pd(:,:) => null()
  real(kind=jprb), pointer :: vd(:,:) => null()   
  real(kind=jprb), pointer :: nhx(:,:) => null()
  real(kind=jprb), pointer :: edot(:,:) => null()
  real(kind=jprb), pointer :: vcasrs(:,:) => null()
  real(kind=jprb), pointer :: rdlasr(:,:) => null()
  real(kind=jprb), pointer :: sgrtl(:,:) => null()
  real(kind=jprb), pointer :: sgrtm(:,:) => null()
  real(kind=jprb), pointer :: unl(:,:) => null()
  real(kind=jprb), pointer :: unl_si(:,:) => null()
  real(kind=jprb), pointer :: vnl(:,:) => null()
  real(kind=jprb), pointer :: vnl_si(:,:) => null()
  real(kind=jprb), pointer :: tnl(:,:) => null()
  real(kind=jprb), pointer :: tnl_si(:,:) => null()
  real(kind=jprb), pointer :: spnl(:,:)  => null()
  real(kind=jprb), pointer :: spnl_si(:,:)  => null()
  real(kind=jprb), pointer :: vwvnl(:,:) => null()
  real(kind=jprb), pointer :: vdnl_si(:,:) => null()
  real(kind=jprb), pointer :: pdnl(:,:) => null()
  real(kind=jprb), pointer :: pdnl_si(:,:) => null()
  real(kind=jprb), pointer :: gw(:,:) => null()
  real(kind=jprb), pointer :: curhs(:,:) => null()
  real(kind=jprb), pointer :: cvrhs(:,:) => null()
  real(kind=jprb), pointer :: ctrhs(:,:) => null()
  real(kind=jprb), pointer :: csprhs(:) => null()
  real(kind=jprb), pointer :: cspdrhs(:,:) => null()
  real(kind=jprb), pointer :: csvdrhs(:,:) => null()
  real(kind=jprb), pointer :: cunl(:,:) => null()
  real(kind=jprb), pointer :: cvnl(:,:) => null()
  real(kind=jprb), pointer :: ctnl(:,:) => null()
  real(kind=jprb), pointer :: cspnl(:,:) => null()
  real(kind=jprb), pointer :: cvwvnl(:,:) => null()
  real(kind=jprb), pointer :: cspdnl(:,:) => null()
  real(kind=jprb), pointer :: cpdnl(:,:) => null()
  real(kind=jprb), pointer :: cupt(:,:) => null()
  real(kind=jprb), pointer :: cvpt(:,:) => null()
  real(kind=jprb), pointer :: ctpt(:,:) => null()
  real(kind=jprb), pointer :: cpdpt(:,:) => null()
  real(kind=jprb), pointer :: cvdpt(:,:) => null()
  real(kind=jprb), pointer :: dphi(:,:) => null()
  real(kind=jprb), pointer :: nhxnl(:,:) => null()
  real(kind=jprb), pointer :: cnhxnl(:,:) => null()
  ! GFL
  real(kind=jprb), pointer :: q(:,:) => null()
  real(kind=jprb), pointer :: o3(:,:) => null()
  real(kind=jprb), pointer :: l(:,:) => null()
  real(kind=jprb), pointer :: i(:,:) => null()
  real(kind=jprb), pointer :: a(:,:) => null()
  real(kind=jprb), pointer :: s(:,:) => null()
  real(kind=jprb), pointer :: r(:,:) => null()
  real(kind=jprb), pointer :: g(:,:) => null()
  real(kind=jprb), pointer :: h(:,:) => null()
  real(kind=jprb), pointer :: lconv(:,:) => null()
  real(kind=jprb), pointer :: iconv(:,:) => null()
  real(kind=jprb), pointer :: rconv(:,:) => null()
  real(kind=jprb), pointer :: sconv(:,:) => null()
  real(kind=jprb), pointer :: tke(:,:) => null()
  real(kind=jprb), pointer :: tte(:,:) => null()
  real(kind=jprb), pointer :: efb1(:,:) => null()
  real(kind=jprb), pointer :: efb2(:,:) => null()
  real(kind=jprb), pointer :: efb3(:,:) => null()
  real(kind=jprb), pointer :: mxl(:,:) => null()
  real(kind=jprb), pointer :: src(:,:) => null()
  real(kind=jprb), pointer :: shtur(:,:) => null()
  real(kind=jprb), pointer :: fqtur(:,:) => null()
  real(kind=jprb), pointer :: fstur(:,:) => null()
  real(kind=jprb), pointer :: cvv(:,:) => null()
  real(kind=jprb), pointer :: rkth(:,:) => null()
  real(kind=jprb), pointer :: rktqv(:,:) => null()
  real(kind=jprb), pointer :: rktqc(:,:) => null()
  real(kind=jprb), pointer :: cpf(:,:) => null()
  real(kind=jprb), pointer :: uom(:,:) => null()
  real(kind=jprb), pointer :: ual(:,:) => null()
  real(kind=jprb), pointer :: dom(:,:) => null()
  real(kind=jprb), pointer :: dal(:,:) => null()
  real(kind=jprb), pointer :: uen(:,:) => null()
  real(kind=jprb), pointer :: unebh(:,:) => null()
  real(kind=jprb), pointer :: spf(:,:) => null()
  real(kind=jprb), pointer :: cvgq(:,:) => null()
  real(kind=jprb), pointer :: lrad(:,:) => null()
  real(kind=jprb), pointer :: irad(:,:) => null()
  real(kind=jprb), pointer :: rspec(:,:) => null()
  real(kind=jprb), pointer :: extra3d(:,:,:) => null()
  real(kind=jprb), pointer :: ezdiag(:,:,:) => null()
  
  ! pressure
  real(kind=jprb), pointer :: pre(:,:) => null()
  real(kind=jprb), pointer :: pref(:,:) => null()
  real(kind=jprb), pointer :: delp(:,:) => null()
  ! GMVS
  real(kind=jprb), pointer :: sp(:)  => null()
  real(kind=jprb), pointer :: csppt(:)  => null()
  real(kind=jprb), pointer :: dbbc(:)  => null()
  real(kind=jprb), pointer :: gws(:)  => null()
  real(kind=jprb), pointer :: spnl2(:)  => null()
  real(kind=jprb), pointer :: cspnl2(:)  => null()

  ! For LELAM
  real(kind=jprb), pointer :: u_mean(:) => null()
  real(kind=jprb), pointer :: v_mean(:) => null()
  
  ! SLB2
  real(kind=jprb), pointer :: vvel(:,:) => null()
  ! Constants
  real(kind=jprb), pointer :: orog(:) => null()
  real(kind=jprb), pointer :: cori(:) => null()
  real(kind=jprb), pointer :: gnordl(:) => null()
  real(kind=jprb), pointer :: gnordm(:) => null()
  ! Clouds
  real(kind=jprb), pointer :: ccc(:) => null()
  real(kind=jprb), pointer :: lcc(:) => null()
  real(kind=jprb), pointer :: mcc(:) => null()
  real(kind=jprb), pointer :: hcc(:) => null()
  real(kind=jprb), pointer :: tcc(:) => null()
  ! Surface
  ! Group SB
  real(kind=jprb), pointer :: sb_q(:,:) => null()
  ! Group SG
  real(kind=jprb), pointer :: sg_f(:) => null()
  real(kind=jprb), pointer :: sg_a(:) => null()
  real(kind=jprb), pointer :: sg_r(:) => null()
  ! Group RR
  real(kind=jprb), pointer :: rr_t(:) => null()
  real(kind=jprb), pointer :: rr_w(:) => null()
  real(kind=jprb), pointer :: rr_ic(:) => null()
  ! Group CL
  real(kind=jprb), pointer :: cl_tcls(:) => null() 
  real(kind=jprb), pointer :: cl_hucls(:) => null() 
  ! Group X2
  real(kind=jprb), pointer :: x2_prwa(:) => null() 
  real(kind=jprb), pointer :: x2_prsn(:) => null() 
  ! Group VF
  real(kind=jprb), pointer :: vf_z0f(:) => null() 
  real(kind=jprb), pointer :: vf_albf(:) => null() 
  real(kind=jprb), pointer :: vf_emisf(:) => null() 
  real(kind=jprb), pointer :: vf_getrl(:) => null() 
  real(kind=jprb), pointer :: vf_lsm(:) => null() 
  real(kind=jprb), pointer :: vf_veg(:) => null() 
  real(kind=jprb), pointer :: vf_cvl(:) => null() 
  real(kind=jprb), pointer :: vf_cvh(:) => null() 
  real(kind=jprb), pointer :: vf_tvl(:) => null() 
  real(kind=jprb), pointer :: vf_tvh(:) => null() 
  real(kind=jprb), pointer :: vf_lail(:) => null() 
  real(kind=jprb), pointer :: vf_laih(:) => null() 
  real(kind=jprb), pointer :: vf_soty(:) => null() 
  real(kind=jprb), pointer :: vf_ci(:) => null() 
  real(kind=jprb), pointer :: vf_ucur(:) => null() 
  real(kind=jprb), pointer :: vf_vcur(:) => null() 
  real(kind=jprb), pointer :: vf_aluvp(:) => null() 
  real(kind=jprb), pointer :: vf_aluvd(:) => null() 
  real(kind=jprb), pointer :: vf_alnip(:) => null() 
  real(kind=jprb), pointer :: vf_alnid(:) => null() 
  ! Group VV
  real(kind=jprb), pointer :: vv_arg(:) => null() 
  real(kind=jprb), pointer :: vv_sab(:) => null() 
  real(kind=jprb), pointer :: vv_hv(:) => null() 
  real(kind=jprb), pointer :: vv_z0h(:) => null() 
  ! Group VN
  real(kind=jprb), pointer :: vn_top(:) => null() 
  real(kind=jprb), pointer :: vn_bas(:) => null() 
  real(kind=jprb), pointer :: vn_acpr(:) => null() 
  real(kind=jprb), pointer :: vn_accpr(:) => null() 
  ! Group WS
  real(kind=jprb), pointer :: ws_char(:) => null() 
  ! Group VD
  real(kind=jprb), pointer :: vd_10nu(:) => null() 
  real(kind=jprb), pointer :: vd_10nv(:) => null() 
  real(kind=jprb), pointer :: vd_upd(:) => null() 
  real(kind=jprb), pointer :: vd_z0f(:) => null() 
  ! Group VX
  real(kind=jprb), pointer :: vx_oro(:) => null() 
  real(kind=jprb), pointer :: vx_tsc(:) => null() 
  real(kind=jprb), pointer :: vx_sno(:) => null() 

  class(field_access),pointer :: dm => null()
  class(field_access),pointer :: dl => null()

  contains

  procedure :: field_map_storage => main_field_map_storage

end type

type, extends(field_metadata_base) :: field_metadata

  contains

  procedure :: field_set_metadata => main_field_set_metadata

end type

! We will always work internally with lists of generic fields, identified 
! by their field ID. 
integer,parameter :: jpnumfids=166
! (F2)
type type_field_id
  integer(kind=jpim) :: u, v, div,vor,t, pd, vd, nhx, edot,vcasrs,rdlasr,&
   & sgrtl,sgrtm,unl,unl_si,vnl,vnl_si,tnl,tnl_si,spnl,spnl_si,vwvnl,&
   & vdnl_si,pdnl,pdnl_si,gw,curhs,cvrhs,ctrhs,csprhs,cspdrhs,csvdrhs,&
   & cunl,cvnl,ctnl,cspnl,cvwvnl,cspdnl,cupt,cvpt,ctpt,cpdpt,cvdpt,dphi,nhxnl,cnhxnl,&
    & q, o3, l, i, a, ghg, grg, aero, phys, s, r, g, h, lconv,iconv,rconv,sconv,&
    & tke,tte,efb1,efb2,efb3,mxl,src,shtur,fqtur,fstur,cvv,cpf,spf,cvgq,&
    & uom,ual,dom,dal,uen,unebh,rkth,rktqv,rktqc,&
    & lrad,irad,rspec,pre, pref, delp, extra3d,ezdiag,&
    & sp, csppt,dbbc,gws,spnl2,cspnl2,u_mean,v_mean,orog, cori, gnordl, gnordm, ccc, lcc, mcc, hcc, tcc, &
    & sb_q, sg_f, sg_a, sg_r, rr_t, rr_w, rr_ic, cl_tcls, &
    & cl_hucls, x2_prwa, x2_prsn, vf_z0f, vf_albf, vf_emisf, vf_getrl, vf_lsm, vf_veg, vf_cvl, &
    & vf_cvh, vf_tvl, vf_tvh, vf_lail, vf_laih, vf_soty, vf_ci, vf_ucur, vf_vcur, &
    & vf_aluvp, vf_aluvd, vf_alnip, vf_alnid, &
    & vv_arg, vv_sab, vv_hv, vv_z0h, vn_top, vn_bas, vn_acpr, vn_accpr, &
    & ws_char, vd_10nu, vd_10nv, vd_upd, vd_z0f, vx_oro, vx_tsc, vx_sno, est, esn, et2, eh2, &
    & ev1, ez, eh, vvel
end type

! (F3)
type(type_field_id), parameter :: fid=type_field_id(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,&
  & 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,&
  & 43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,70,71,&
  & 72,73,74,75,76,77,78,79,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96,97,98,99,100,&
  & 101,102,103,104,105,106,107,108,109,110,111,112,113,114,115,116,117,118,119,120,&
  & 121,122,123,124,125,126,127,128,129,130,131,132,133,134,135,136,137,138,139,140,&
  & 141,142,143,144,145,146,147,148,149,150,151,152,153,154,155,156,157,158,159,160,&
  & 161,162,163,164,165,166)

type(field_metadata) :: main_field_metadata

! 2nd dimension types
integer, parameter :: d2none = 0 ! no second dimension
integer, parameter :: d2full = 1 ! full model levels
integer, parameter :: d2half = 2 ! half model levels
integer, parameter :: d2soil = 3 ! soil model levels
integer, parameter :: nleveltypes_main = 3

! 3rd dimension info - AJGDB where does this come from when it's used for real?
integer, parameter :: nlev_3d = 2

#ifndef FIELD_MOD_TEST
#include "abor1.intfb.h"
#endif

contains

! ---------------------------------------------------------
! (Essentially a constructor) Initialises names, dimensions 
! and other attributes
! ---------------------------------------------------------
subroutine main_field_set_metadata(this,metadata,kleveltypes)
class(field_metadata),    intent(in)    :: this
type(type_fvar), pointer, intent(inout) :: metadata(:)
integer(kind=jpim),       intent(  out) :: kleveltypes

kleveltypes = nleveltypes_main

! (F5) Increment the total number of fields here
allocate(metadata(jpnumfids))

! Main field details and attributes (F6)

! GMV
call set_fvar(metadata,fid%u,'u',2,d2full,'Horizontal wind component',1,KGRIB=NGRBU)
call set_fvar(metadata,fid%v,'v',2,d2full,'Horizontal wind component',1,KGRIB=NGRBV)
call set_fvar(metadata,fid%div,'div',2,d2full,'Divergence',1,KGRIB=NGRBD)
call set_fvar(metadata,fid%vor,'vor',2,d2full,'Vorticity',1,KGRIB=NGRBVO)
call set_fvar(metadata,fid%t,'t',2,d2full,'Temperature',1,KGRIB=NGRBT)
call set_fvar(metadata,fid%pd,'pd',2,d2full,'Pressure Departure (NH only)',1)
call set_fvar(metadata,fid%vd,'vd',2,d2full,'Vertical Divergence (NH only)',1)
call set_fvar(metadata,fid%nhx,'nhx',2,d2full,'NHX term (NH only)',1)
call set_fvar(metadata,fid%edot,'edot',2,d2full,'???',1)
call set_fvar(metadata,fid%vcasrs,'vcasrs',2,d2full,'???',1)
call set_fvar(metadata,fid%rdlasr,'rdlasr',2,d2full,'???',1)
call set_fvar(metadata,fid%sgrtl,'sgrtl',2,d2full,'???',1)
call set_fvar(metadata,fid%sgrtm,'sgrtm',2,d2full,'???',1)
call set_fvar(metadata,fid%unl,'unl',2,d2full,'???',1)
call set_fvar(metadata,fid%unl_si,'unl_si',2,d2full,'???',1)
call set_fvar(metadata,fid%vnl,'vnl',2,d2full,'???',1)
call set_fvar(metadata,fid%vnl_si,'vnl_si',2,d2full,'???',1)
call set_fvar(metadata,fid%tnl,'tnl',2,d2full,'???',1)
call set_fvar(metadata,fid%tnl_si,'tnl_si',2,d2full,'???',1)
call set_fvar(metadata,fid%spnl,'spnl',2,d2full,'???',1)
call set_fvar(metadata,fid%spnl_si,'spnl_si',2,d2full,'???',1)
call set_fvar(metadata,fid%vwvnl,'vwvnl',2,d2full,'???',1)
call set_fvar(metadata,fid%vdnl_si,'vdnl_si',2,d2full,'???',1)
call set_fvar(metadata,fid%pdnl,'pdnl',2,d2full,'???',1)
call set_fvar(metadata,fid%pdnl_si,'pdnl_si',2,d2full,'???',1)
call set_fvar(metadata,fid%gw,'gw',2,d2full,'???',1)
call set_fvar(metadata,fid%curhs,'curhs',2,d2full,'???',1)
call set_fvar(metadata,fid%cvrhs,'cvrhs',2,d2full,'???',1)
call set_fvar(metadata,fid%ctrhs,'ctrhs',2,d2full,'???',1)
call set_fvar(metadata,fid%cspdrhs,'cspdrhs',2,d2full,'???',1)
call set_fvar(metadata,fid%csvdrhs,'csvdrhs',2,d2full,'???',1)
call set_fvar(metadata,fid%cunl,'cunl',2,d2full,'???',1)
call set_fvar(metadata,fid%cvnl,'cvnl',2,d2full,'???',1)
call set_fvar(metadata,fid%ctnl,'ctnl',2,d2full,'???',1)
call set_fvar(metadata,fid%cspnl,'cspnl',2,d2full,'???',1)
call set_fvar(metadata,fid%cvwvnl,'cvwvnl',2,d2full,'???',1)
call set_fvar(metadata,fid%cspdnl,'cspdnl',2,d2full,'???',1)
call set_fvar(metadata,fid%cupt,'cupt',2,d2full,'???',1)
call set_fvar(metadata,fid%cvpt,'cvpt',2,d2full,'???',1)
call set_fvar(metadata,fid%ctpt,'ctpt',2,d2full,'???',1)
call set_fvar(metadata,fid%cpdpt,'cpdpt',2,d2full,'???',1)
call set_fvar(metadata,fid%cvdpt,'cvdpt',2,d2full,'???',1)
call set_fvar(metadata,fid%dphi,'dphi',2,d2full,'???',1)
call set_fvar(metadata,fid%nhxnl,'nhxnl',2,d2full,'???',1)
call set_fvar(metadata,fid%cnhxnl,'cnhxnl',2,d2full,'???',1)


! GFL
call set_fvar(metadata,fid%q,   'q',    2,d2full,'Specific humidity',3,PR=RV,PRCP=RCPV,KGRIB=NGRBQ)
call set_fvar(metadata,fid%o3,  'o3',   2,d2full,'Ozone',3,KGRIB=NGRBO3)
call set_fvar(metadata,fid%l,   'l',    2,d2full,'Cloud liquid water content',3,PR=0.0_JPRB,PRCP=RCW,KGRIB=NGRBCLWC)
call set_fvar(metadata,fid%i,   'i',    2,d2full,'Cloud ice content',3,PR=0.0_JPRB,PRCP=RCS,KGRIB=NGRBCIWC)
call set_fvar(metadata,fid%a,   'a',    2,d2full,'Cloud fraction',3,KGRIB=NGRBCC)
call set_fvar(metadata,fid%ghg, 'ghg',  2,d2full,'Greenhouse gases',3)         ! NFTBC
call set_fvar(metadata,fid%grg, 'grg',  2,d2full,'Reactive gases',3)           ! NFTBC
call set_fvar(metadata,fid%aero,'aero', 2,d2full,'Aerosols',3)                 ! NFTBC
call set_fvar(metadata,fid%phys,'phys ',2,d2full,'Diagnostic moist physics',3) ! NFTBC
call set_fvar(metadata,fid%s,   's',    2,d2full,'Snow water content',3,PR=0.0_JPRB,PRCP=RCS,KGRIB=NGRBCSWC)
call set_fvar(metadata,fid%r,   'r',    2,d2full,'Rain water content',3,PR=0.0_JPRB,PRCP=RCW,KGRIB=NGRBCRWC)
call set_fvar(metadata,fid%g,   'g',    2,d2full,'Graupel water content',3,PR=0.0_JPRB,PRCP=RCS)
call set_fvar(metadata,fid%h,   'h',    2,d2full,'Hail water content',3,PR=0.0_JPRB,PRCP=RCS)
call set_fvar(metadata,fid%lconv,   'lconv',    2,d2full,'Liquid water (CONV. PART)',3,PR=0.0_JPRB,PRCP=RCW)
call set_fvar(metadata,fid%iconv,   'iconv',    2,d2full,'Ice    water (CONV. PART)',3,PR=0.0_JPRB,PRCP=RCS)
call set_fvar(metadata,fid%rconv,   'rconv',    2,d2full,'Rain         (CONV. PART)',3,PR=0.0_JPRB,PRCP=RCW)
call set_fvar(metadata,fid%sconv,   'sconv',    2,d2full,'Snow         (CONV. PART)',3,PR=0.0_JPRB,PRCP=RCS)
call set_fvar(metadata,fid%tke,   'tke',    2,d2full,'Total kinetic energy',3)
call set_fvar(metadata,fid%tte,   'tte',    2,d2full,'Turbulent Total Energy',3)
call set_fvar(metadata,fid%efb1,   'efb1',    2,d2full,'First variable EFB scheme',3)
call set_fvar(metadata,fid%efb2,   'efb2',    2,d2full,'Second variable EFB scheme',3)
call set_fvar(metadata,fid%efb3,   'efb3',    2,d2full,'Third variable EFB scheme',3)
call set_fvar(metadata,fid%mxl,   'mxl',    2,d2full,'Prognostic mixing length',3)
call set_fvar(metadata,fid%src,   'src',    2,d2full,'Second-order flux for AROME s"rc"/2Sigma_s2 multiplied by Lambda_3',3)
call set_fvar(metadata,fid%shtur,   'shtur',    2,d2full,'Shear source term for turbulence',3)
call set_fvar(metadata,fid%fqtur,   'fqtur',    2,d2full,'Flux form source term for turbulence -moisture',3)
call set_fvar(metadata,fid%fstur,   'fstur',    2,d2full,'Flux form source term for turbulence -enthalpy',3)
call set_fvar(metadata,fid%cvv,   'cvv',    2,d2full,'Convective Vertical Velocity',3)
call set_fvar(metadata,fid%rkth,   'rkth',    2,d2full,'Rasch-Kristjansson H tendency',3)
call set_fvar(metadata,fid%rktqv,   'rktqv',    2,d2full,'Rasch-Kristjansson Qv tendency',3)
call set_fvar(metadata,fid%rktqc,   'rktqc',    2,d2full,'Rasch-Kristjansson Qc tendency',3)
call set_fvar(metadata,fid%cpf,   'cpf',    2,d2full,'Convective Precipitation Flux',3)
call set_fvar(metadata,fid%spf,   'spf',    2,d2full,' Stratiform Precipitation Flux',3)
call set_fvar(metadata,fid%cvgq,   'cvgq',    2,d2full,'Moisture Convergence for french physics',3)
call set_fvar(metadata,fid%uom,   'uom',    2,d2full,'Updraught vert velocity ',3)
call set_fvar(metadata,fid%ual,   'ual',    2,d2full,'Updraught mesh fraction ',3)
call set_fvar(metadata,fid%dom,   'dom',    2,d2full,'Downdraught vert velocity ',3)
call set_fvar(metadata,fid%dal,   'dal',    2,d2full,'Downdraught mesh fraction ',3)
call set_fvar(metadata,fid%uen,   'uen',    2,d2full,'Updraught entrainment ',3)
call set_fvar(metadata,fid%unebh,   'unebh',    2,d2full,'pseudo-historic convective ',3)
call set_fvar(metadata,fid%lrad,   'lrad',    2,d2full,'Radiative cloud Liquid water',3)
call set_fvar(metadata,fid%irad,   'irad',    2,d2full,'Radiative cloud Ice water',3)
call set_fvar(metadata,fid%rspec,   'rspec',    2,d2full,'Specific gas constant',3)
call set_fvar(metadata,fid%extra3d,  'extra3d',   3,d2full,'Extra 3D fields',3,kdim3=nlev_3d)
call set_fvar(metadata,fid%ezdiag,   'ezdiag',    3,d2full,'Easy diagnostics???',3,kdim3=nlev_3d)
! Pressure
call set_fvar(metadata,fid%pre, 'pre', 2,d2half,'Half level pressure',0)
call set_fvar(metadata,fid%pref,'pref',2,d2full,'Full level pressure',0)
call set_fvar(metadata,fid%delp,'delp',2,d2full,'Pressure difference across layers',0)
! GMVS
call set_fvar(metadata,fid%sp,'sp',1,d2none,'Surface pressure (GMVS)',2,KGRIB=NGRBLNSP)
call set_fvar(metadata,fid%csppt,'csppt',1,d2none,'???',2)
call set_fvar(metadata,fid%dbbc,'dbbc',1,d2none,'???',2)
call set_fvar(metadata,fid%gws,'gws',1,d2none,'???',2)
call set_fvar(metadata,fid%csprhs,'csprhs',1,d2none,'???',2)
call set_fvar(metadata,fid%cspnl2,'cspnl2',1,d2none,'???',2)
call set_fvar(metadata,fid%spnl2,'spnl2',1,d2none,'???',2)

call set_fvar(metadata,fid%u_mean,'u_mean',0,d2full,'???',13)
call set_fvar(metadata,fid%v_mean,'v_mean',0,d2full,'???',13)
! Constants
call set_fvar(metadata,fid%orog,  'orog',  1,d2none,'Orography',0) 
call set_fvar(metadata,fid%cori,  'cori',  1,d2none,'Coriolis parameter',0) 
call set_fvar(metadata,fid%gnordl,'gnordl',1,d2none,'Zonal component of vector directed towards geographic North',0)
call set_fvar(metadata,fid%gnordm,'gnordm',1,d2none,'Meridional component of vector directed towards geographic North',0) 
! Cloud
call set_fvar(metadata,fid%ccc,   'ccc',   1,d2none,'Convective cloud cover',0) 
call set_fvar(metadata,fid%lcc,   'lcc',   1,d2none,'Low cloud cover',0) 
call set_fvar(metadata,fid%mcc,   'mcc',   1,d2none,'Middle cloud cover',0) 
call set_fvar(metadata,fid%hcc,   'hcc',   1,d2none,'High cloud cover',0) 
call set_fvar(metadata,fid%tcc,   'tcc',   1,d2none,'Total cloud cover',0) 
! Surface
! Group SB
call set_fvar(metadata,fid%sb_q,'sb_q',2,d2soil,'Liquid water content (group SB=SOILB)',4)
! Group SG
call set_fvar(metadata,fid%sg_f,'sg_f',1,d2none,'Content of surface snow (group SG=SNOWG)',5)
call set_fvar(metadata,fid%sg_a,'sg_a',1,d2none,'Snow albedo (group SG=SNOWG)',5)
call set_fvar(metadata,fid%sg_r,'sg_r',1,d2none,'Snow density (group SG=SNOWG)',5)
! Group RR
call set_fvar(metadata,fid%rr_t, 'rr_t', 1,d2none,'Skin temperature (Ts) (group RR=RESVR)',6)
call set_fvar(metadata,fid%rr_w, 'rr_w', 1,d2none,'Superficial reservoir water content (Ws) (group RR=RESVR)',6)
call set_fvar(metadata,fid%rr_ic,'rr_ic',1,d2none,'Superficial reservoir ice (group RR=RESVR)',6)
! Group CL
call set_fvar(metadata,fid%cl_tcls, 'cl_tcls', 1,d2none,'2m temperature (group CL=CLS)',7)
call set_fvar(metadata,fid%cl_hucls,'cl_hucls',1,d2none,'2m humidity (group CL=CLS)',7)
! Group X2
call set_fvar(metadata,fid%x2_prwa,'x2_prwa',1,d2none,'Liquid precipitation fields in CANARI (group X2=XTRP2)',8)
call set_fvar(metadata,fid%x2_prsn,'x2_prsn',1,d2none,'Solid precipitation fields in CANARI (group X2=XTRP2)',8)
! Group VF
call set_fvar(metadata,fid%vf_z0f,  'vf_z0f',  1,d2none,'Gravity times surface roughness length (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_albf, 'vf_albf', 1,d2none,'Surface shortwave albedo (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_emisf,'vf_emisf',1,d2none,'Surface longwave emissivity (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_getrl,'vf_getrl',1,d2none,'Standard devaition of orography (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_lsm,  'vf_lsm',  1,d2none,'Land-sea mask (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_veg,  'vf_veg',  1,d2none,'Vegetation cover (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_cvl,  'vf_cvl',  1,d2none,'Low vegetation cover (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_cvh,  'vf_cvh',  1,d2none,'High vegetation cover (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_tvl,  'vf_tvl',  1,d2none,'Low vegetation type (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_tvh,  'vf_tvh',  1,d2none,'High vegetation type (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_lail, 'vf_lail', 1,d2none,'Low vegetation LAI (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_laih, 'vf_laih', 1,d2none,'High vegetation LAI (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_soty, 'vf_soty', 1,d2none,'Soil type (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_ci,   'vf_ci',   1,d2none,'Sea ice fraction (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_ucur, 'vf_ucur', 1,d2none,'U-component of the ocean current (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_vcur, 'vf_vcur', 1,d2none,'V-component of the ocean current (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_aluvp,'vf_aluvp',1,d2none,'MODIS-derived parallel albedo for shortwave radiation (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_aluvd,'vf_aluvd',1,d2none,'MODIS-derived diffuse albedo for shortwave radiation (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_alnip,'vf_alnip',1,d2none,'MODIS-derived parallel albedo for longwave radiation (group VF=VARSF)',9)
call set_fvar(metadata,fid%vf_alnid,'vf_alnid',1,d2none,'MODIS-derived diffuse albedo for longwave radiation  (group VF=VARSF)')
! Group VV
call set_fvar(metadata,fid%vv_arg,  'vv_arg',1,d2none,'Silt percentage within soil (group VV=VCLIV)',10)
call set_fvar(metadata,fid%vv_sab,  'vv_sab',1,d2none,'Percentage of sand within the soil (group VV=VCLIV)',10)
call set_fvar(metadata,fid%vv_hv,   'vv_hv', 1,d2none,'Resistance to evapotranspiration (group VV=VCLIV)',10)
call set_fvar(metadata,fid%vv_z0h,  'vv_z0h',1,d2none,'Gravity times roughness length for heat (group VV=VCLIV)',10)
! Group VN
call set_fvar(metadata,fid%vn_top,'vn_top',1,d2none,'index of convective cloud top (group VN=VCLIN)',11)
call set_fvar(metadata,fid%vn_bas,'vn_bas',1,d2none,'index of convective cloud base (group VN=VCLIN)',11)
call set_fvar(metadata,fid%vn_acpr,'vn_acpr',1,d2none,'averaged cumulative precipitation (group VN=VCLIN)',11)
call set_fvar(metadata,fid%vn_accpr,'vn_accpr',1,d2none,'accumulated total precipitation for assimilation (group VN=VCLIN)',11)
! Group WS
call set_fvar(metadata,fid%ws_char,'ws_char',1,d2none,'Charnock parameter as modified by the wave model (group WS=WAVES)',12)
call set_fvar(metadata,fid%vd_10nu,'vd_10nu',1,d2none,'10m neutral U-wind (group VD=VDIAG)',12)
call set_fvar(metadata,fid%vd_10nv,'vd_10nv',1,d2none,'10m neutral V-wind (group VD=VDIAG)',12)
call set_fvar(metadata,fid%vd_upd, 'vd_upd', 1,d2none,'Indicates if model has run - neutral wind hack',12)
call set_fvar(metadata,fid%vd_z0f, 'vd_z0f', 1,d2none,'Gravity times surface roughness length (group VD=VDIAG)',12)
! Group VX
call set_fvar(metadata,fid%vx_oro,'vx_oro',1,d2none,'Climatological surface geopotential (group VX=VCLIX)',13)
call set_fvar(metadata,fid%vx_tsc,'vx_tsc',1,d2none,'Climatological surface temperature (group VX=VCLIX)',13)
call set_fvar(metadata,fid%vx_sno,'vx_sno',1,d2none,'Climatological snow cover (group VX=VCLIX)',13)
! Canari 2D and 3D model errors
call set_fvar(metadata,fid%est,'est',1,d2none,'2D model errors statistics',0)
call set_fvar(metadata,fid%esn,'esn',1,d2none,'2D model errors statistics',0)
call set_fvar(metadata,fid%et2,'et2',1,d2none,'2D model errors statistics',0)
call set_fvar(metadata,fid%eh2,'eh2',1,d2none,'2D model errors statistics',0)
call set_fvar(metadata,fid%ev1,'ev1',1,d2none,'2D model errors statistics',0)
call set_fvar(metadata,fid%ez, 'ez', 2,d2full,'3D model errors statistics',0)
call set_fvar(metadata,fid%eh, 'eh', 2,d2full,'3D model errors statistics',0)
! SLB2 fields (whatever they are - NFTBC AJG)
call set_fvar(metadata,fid%vvel,'vvel',2,d2full,'Vertical velocity',0)

end subroutine main_field_set_metadata

! -------------------------------------------------
!
! Perhaps clunky. This kind of technique was not
! used for the GOMs, because it could be quite slow 
! in that context. It should be more appropriate 
! here when the number of calls should not be too 
! large.
! -------------------------------------------------
subroutine main_field_map_storage(this, kid, storage_1d, storage_2d, storage_3d, ld_nullify)

class(field_access),               intent(inout) :: this
integer(kind=jpim),                intent(in)    :: kid
real(kind=jprb), optional, target, intent(in)    :: storage_1d(:), storage_2d(:,:),storage_3d(:,:,:)
logical, optional,                 intent(in)    :: ld_nullify 

logical :: ll_nullify
real(kind=jprb), pointer :: p1d(:), p2d(:,:),p3d(:,:,:)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FIELD_DEFINITIONS:FIELD_MAP_STORAGE',0,ZHOOK_HANDLE)
ll_nullify = .false.
if (present(ld_nullify)) ll_nullify = ld_nullify

if(ll_nullify) then
  p1d=>null()
  p2d=>null()
  p3d=>null()
else
  if(present(storage_1d)) p1d => storage_1d
  if(present(storage_2d)) p2d => storage_2d
  if(present(storage_3d)) p3d => storage_3d
endif

! Field name mapping (F7)
select case(kid)

! GMV
case(fid%u)
  this%u => p2d 
case(fid%v)
  this%v => p2d 
case(fid%div)
  this%div => p2d
case(fid%vor)
  this%vor => p2d
case(fid%t)
  this%t => p2d
case(fid%pd)
  this%pd => p2d 
case(fid%vd)
  this%vd => p2d 
case(fid%nhx)
  this%nhx => p2d
case(fid%edot)
  this%edot => p2d
case(fid%vcasrs)
  this%vcasrs => p2d
case(fid%rdlasr)
  this%rdlasr => p2d
case(fid%sgrtl)
  this%sgrtl => p2d
case(fid%sgrtm)
  this%sgrtm => p2d
case(fid%unl)
  this%unl => p2d
case(fid%unl_si)
  this%unl_si => p2d
case(fid%vnl)
  this%vnl => p2d
case(fid%vnl_si)
  this%vnl_si => p2d
case(fid%tnl)
  this%tnl => p2d
case(fid%tnl_si)
  this%tnl_si => p2d
case(fid%spnl)
  this%spnl => p2d
case(fid%spnl_si)
  this%spnl_si => p2d
case(fid%vwvnl)
  this%vwvnl => p2d
case(fid%vdnl_si)
  this%vdnl_si => p2d
case(fid%pdnl)
  this%pdnl => p2d
case(fid%pdnl_si)
  this%pdnl_si => p2d
case(fid%gw)
  this%gw => p2d
case(fid%curhs)
  this%curhs => p2d
case(fid%cvrhs)
  this%cvrhs => p2d
case(fid%ctrhs)
  this%ctrhs => p2d
case(fid%cspdrhs)
  this%cspdrhs => p2d
case(fid%csvdrhs)
  this%csvdrhs => p2d
case(fid%cunl)
  this%cunl => p2d
case(fid%cvnl)
  this%cvnl => p2d
case(fid%ctnl)
  this%ctnl => p2d
case(fid%cspnl)
  this%cspnl => p2d
case(fid%cvwvnl)
  this%cvwvnl => p2d
case(fid%cspdnl)
  this%cspdnl => p2d
case(fid%cupt)
  this%cupt => p2d
case(fid%cvpt)
  this%cvpt => p2d
case(fid%ctpt)
  this%ctpt=> p2d
case(fid%cpdpt)
  this%cpdpt => p2d
case(fid%cvdpt)
  this%cvdpt => p2d
case(fid%dphi)
  this%dphi => p2d
case(fid%nhxnl)
  this%nhxnl => p2d
case(fid%cnhxnl)
  this%cnhxnl => p2d

! GFL      
case(fid%q)
  this%q  => p2d 
case(fid%o3)
  this%o3 => p2d 
case(fid%l)
  this%l  => p2d
case(fid%i)
  this%i  => p2d
case(fid%a)
  this%a  => p2d
case(fid%s)
  this%s  => p2d
case(fid%r)
  this%r  => p2d
case(fid%g)
  this%g  => p2d
case(fid%h)
  this%h  => p2d
case(fid%lconv)
  this%lconv  => p2d
case(fid%iconv)
  this%iconv  => p2d
case(fid%rconv)
  this%rconv  => p2d
case(fid%sconv)
  this%sconv  => p2d
case(fid%tke)
  this%tke  => p2d
case(fid%tte)
  this%tte  => p2d
case(fid%efb1)
  this%efb1  => p2d
case(fid%efb2)
  this%efb2  => p2d
case(fid%efb3)
  this%efb3  => p2d
case(fid%mxl)
  this%mxl  => p2d
case(fid%src)
  this%src  => p2d
case(fid%shtur)
  this%shtur  => p2d
case(fid%fqtur)
  this%fqtur  => p2d
case(fid%fstur)
  this%fstur  => p2d
case(fid%cvv)
  this%cvv  => p2d
case(fid%rkth)
  this%rkth  => p2d
case(fid%rktqv)
  this%rktqv  => p2d
case(fid%rktqc)
  this%rktqc  => p2d
case(fid%cpf)
  this%cpf  => p2d
case(fid%spf)
  this%spf  => p2d
case(fid%cvgq)
  this%cvgq  => p2d
case(fid%uom)
  this%uom  => p2d
case(fid%ual)
  this%ual  => p2d
case(fid%dom)
  this%dom  => p2d
case(fid%dal)
  this%dal  => p2d
case(fid%uen)
  this%uen  => p2d
case(fid%unebh)
  this%unebh  => p2d
case(fid%lrad)
  this%lrad  => p2d
case(fid%irad)
  this%irad  => p2d
case(fid%rspec)
  this%rspec  => p2d
case(fid%extra3d)
  this%extra3d  => p3d
case(fid%ezdiag)
  this%ezdiag  => p3d

! Pressure
case(fid%pre)
  this%pre  => p2d
case(fid%pref)
  this%pref  => p2d
case(fid%delp)
  this%delp  => p2d

! GMVS
case(fid%sp)
  this%sp  => p1d
case(fid%csppt)
  this%csppt  => p1d
case(fid%dbbc)
  this%dbbc  => p1d
case(fid%gws)
  this%gws  => p1d
case(fid%csprhs)
  this%csprhs => p1d
case(fid%spnl2)
  this%spnl2 => p1d
case(fid%cspnl2)
  this%cspnl2 => p1d

! mean winds for lelem
case(fid%u_mean)
  this%u_mean => p1d
case(fid%v_mean)
  this%v_mean => p1d

! Constants
case(fid%orog)
  this%orog  => p1d
case(fid%cori)
  this%cori  => p1d
case(fid%gnordl)
  this%gnordl  => p1d
case(fid%gnordm)
  this%gnordm  => p1d

!Cloud
case(fid%ccc)
  this%ccc  => p1d
case(fid%lcc)
  this%lcc  => p1d
case(fid%mcc)
  this%mcc  => p1d
case(fid%hcc)
  this%hcc  => p1d
case(fid%tcc)
  this%tcc  => p1d

! Surface

! Group SB
case(fid%sb_q)
  this%sb_q  => p2d

! Group SG
case(fid%sg_f)
  this%sg_f  => p1d
case(fid%sg_a)
  this%sg_a  => p1d
case(fid%sg_r)
  this%sg_r  => p1d

! Group RR
case(fid%rr_t)
  this%rr_t  => p1d
case(fid%rr_w)
  this%rr_w  => p1d
case(fid%rr_ic)
  this%rr_ic => p1d

! Group CL
case(fid%cl_tcls)
  this%cl_tcls  => p1d
case(fid%cl_hucls)
  this%cl_hucls  => p1d

! Group X2
case(fid%x2_prwa)
  this%x2_prwa  => p1d
case(fid%x2_prsn)
  this%x2_prsn  => p1d

! Group VF
case(fid%vf_z0f)
  this%vf_z0f  => p1d
case(fid%vf_albf)
  this%vf_albf  => p1d
case(fid%vf_emisf)
  this%vf_emisf  => p1d
case(fid%vf_getrl)
  this%vf_getrl  => p1d
case(fid%vf_lsm)
  this%vf_lsm  => p1d
case(fid%vf_veg)
  this%vf_veg  => p1d
case(fid%vf_cvl)
  this%vf_cvl  => p1d
case(fid%vf_cvh)
  this%vf_cvh  => p1d
case(fid%vf_tvl)
  this%vf_tvl  => p1d
case(fid%vf_tvh)
  this%vf_tvh  => p1d
case(fid%vf_lail)
  this%vf_lail  => p1d
case(fid%vf_laih)
  this%vf_laih  => p1d
case(fid%vf_soty)
  this%vf_soty  => p1d
case(fid%vf_ci)
  this%vf_ci  => p1d
case(fid%vf_ucur)
  this%vf_ucur  => p1d
case(fid%vf_vcur)
  this%vf_vcur  => p1d
case(fid%vf_aluvp)
  this%vf_aluvp  => p1d
case(fid%vf_aluvd)
  this%vf_aluvd  => p1d
case(fid%vf_alnip)
  this%vf_alnip  => p1d
case(fid%vf_alnid)
  this%vf_alnid  => p1d

! Group VV
case(fid%vv_arg)
  this%vv_arg  => p1d
case(fid%vv_sab)
  this%vv_sab  => p1d
case(fid%vv_hv)
  this%vv_hv  => p1d
case(fid%vv_z0h)
  this%vv_z0h  => p1d

! Group VN
case(fid%vn_top)
  this%vn_top  => p1d
case(fid%vn_bas)
  this%vn_bas  => p1d
case(fid%vn_acpr)
  this%vn_acpr  => p1d
case(fid%vn_accpr)
  this%vn_accpr  => p1d

! Group WS
case(fid%ws_char)
  this%ws_char  => p1d

! Group VD
case(fid%vd_10nu)
  this%vd_10nu  => p1d
case(fid%vd_10nv)
  this%vd_10nv  => p1d
case(fid%vd_upd)
  this%vd_upd   => p1d
case(fid%vd_z0f)
  this%vd_z0f   => p1d

! Group VX
case(fid%vx_oro)
  this%vx_oro   => p1d
case(fid%vx_tsc)
  this%vx_tsc   => p1d
case(fid%vx_sno)
  this%vx_sno   => p1d

! SLB2
case(fid%vvel)
  this%vvel   => p2d

case default

  call abor1('Missing variable in pointer mapping case statement')

end select
IF (LHOOK) CALL DR_HOOK('FIELD_DEFINITIONS:MAIN_FIELD_MAP_STORAGE',1,ZHOOK_HANDLE)

end subroutine

end module 

