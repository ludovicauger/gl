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
  real(kind=jprb), pointer :: prehyds(:)  => null()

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
  real(kind=jprb), pointer :: sb_t(:,:) => null()
  real(kind=jprb), pointer :: sb_q(:,:) => null()
  real(kind=jprb), pointer :: sb_tl(:,:) => null()
  ! Group SG
  real(kind=jprb), pointer :: sg_f(:) => null()
  real(kind=jprb), pointer :: sg_a(:) => null()
  real(kind=jprb), pointer :: sg_r(:) => null()
  real(kind=jprb), pointer :: sg_t(:) => null()
  ! Group SL
  real(kind=jprb), pointer :: sl_lict(:) => null()
  real(kind=jprb), pointer :: sl_lmlt(:) => null()
  real(kind=jprb), pointer :: sl_ltlt(:) => null()
  real(kind=jprb), pointer :: sl_lblt(:) => null()
  real(kind=jprb), pointer :: sl_lshf(:) => null()
  real(kind=jprb), pointer :: sl_licd(:) => null()
  real(kind=jprb), pointer :: sl_lmld(:) => null()
  ! Group RR
  real(kind=jprb), pointer :: rr_t(:) => null()
  real(kind=jprb), pointer :: rr_w(:) => null()
  real(kind=jprb), pointer :: rr_fc(:) => null()
  real(kind=jprb), pointer :: rr_ic(:) => null()
  real(kind=jprb), pointer :: rr_fp1(:) => null()
  ! Group CL
  real(kind=jprb), pointer :: cl_tcls(:) => null() 
  real(kind=jprb), pointer :: cl_hucls(:) => null() 
  ! Group OM=OML: prognostic quantities for ocean mixed layer model (KPP/TKE)
  real(kind=jprb), pointer :: om_to(:) => null() 
  real(kind=jprb), pointer :: om_so(:) => null() 
  real(kind=jprb), pointer :: om_uo(:) => null() 
  real(kind=jprb), pointer :: om_vo(:) => null() 
  ! Group EP=EXTRP: extra 3-d prognostic fields
  real(kind=jprb), pointer :: ep_ep(:,:) => null()
  ! Group X2=XTRP2: extra 2-d prognostic fields
  real(kind=jprb), pointer :: x2_x2(:,:) => null() 
  ! Group CI=CANRI: 2-d prognostic fields for CANARI
  real(kind=jprb), pointer :: ci_ci(:,:) => null() 
  ! Group VF
  real(kind=jprb), pointer :: vf_z0f(:) => null() 
  real(kind=jprb), pointer :: vf_albf(:) => null() 
  real(kind=jprb), pointer :: vf_emisf(:) => null() 
  real(kind=jprb), pointer :: vf_getrl(:) => null() 
  real(kind=jprb), pointer :: vf_lsm(:) => null() 
  real(kind=jprb), pointer :: vf_veg(:) => null() 
  real(kind=jprb), pointer :: vf_vrlan(:) => null() 
  real(kind=jprb), pointer :: vf_vrldi(:) => null() 
  real(kind=jprb), pointer :: vf_sig(:) => null() 
  real(kind=jprb), pointer :: vf_albsf(:) => null() 
  real(kind=jprb), pointer :: vf_lan(:) => null() 
  real(kind=jprb), pointer :: vf_sst(:) => null() 
  real(kind=jprb), pointer :: vf_sss(:) => null() 
  real(kind=jprb), pointer :: vf_lz0h(:) => null() 
  real(kind=jprb), pointer :: vf_cvl(:) => null() 
  real(kind=jprb), pointer :: vf_cvh(:) => null() 
  real(kind=jprb), pointer :: vf_tvl(:) => null() 
  real(kind=jprb), pointer :: vf_tvh(:) => null() 
  real(kind=jprb), pointer :: vf_lail(:) => null() 
  real(kind=jprb), pointer :: vf_laih(:) => null() 
  real(kind=jprb), pointer :: vf_soty(:) => null() 
  real(kind=jprb), pointer :: vf_clk(:) => null() 
  real(kind=jprb), pointer :: vf_dl(:) => null() 
  real(kind=jprb), pointer :: vf_ci(:) => null() 
  real(kind=jprb), pointer :: vf_ucur(:) => null() 
  real(kind=jprb), pointer :: vf_vcur(:) => null()
  real(kind=jprb), pointer :: vf_z0rlf(:) => null()
  real(kind=jprb), pointer :: vf_co2o(:) => null()
  real(kind=jprb), pointer :: vf_co2b(:) => null()
  real(kind=jprb), pointer :: vf_co2a(:) => null()
  real(kind=jprb), pointer :: vf_co2f(:) => null()
  real(kind=jprb), pointer :: vf_cgpp(:) => null()
  real(kind=jprb), pointer :: vf_crec(:) => null()
  real(kind=jprb), pointer :: vf_ch4ag(:) => null()
  real(kind=jprb), pointer :: vf_ch4f(:) => null()
  real(kind=jprb), pointer :: vf_sdfor(:) => null()
  real(kind=jprb), pointer :: vf_aluvp(:) => null() 
  real(kind=jprb), pointer :: vf_aluvd(:) => null() 
  real(kind=jprb), pointer :: vf_alnip(:) => null() 
  real(kind=jprb), pointer :: vf_alnid(:) => null() 
  real(kind=jprb), pointer :: vf_fp1(:) => null()    ! surface orography in the 2nd part of FULLPOS-927
  real(kind=jprb), pointer :: vf_bcbf(:) => null()   ! black carbon biogenic
  real(kind=jprb), pointer :: vf_bcff(:) => null()   ! black carbon fossil fuel
  real(kind=jprb), pointer :: vf_bcgf(:) => null()   ! black carbon gfed
  real(kind=jprb), pointer :: vf_ombf(:) => null()   ! organic matter biogenic
  real(kind=jprb), pointer :: vf_omff(:) => null()   ! organic matter fossil fuel
  real(kind=jprb), pointer :: vf_omgf(:) => null()   ! organic matter gfed
  real(kind=jprb), pointer :: vf_injf(:) => null()   ! height of maximum injection for biomass burning emissions
  real(kind=jprb), pointer :: vf_so2l(:) => null()   ! sulphate low-level 
  real(kind=jprb), pointer :: vf_so2h(:) => null()   ! sulphate higher-level 
  real(kind=jprb), pointer :: vf_sogf(:) => null()   ! sulphate gfed
  real(kind=jprb), pointer :: vf_soa(:) => null()    ! secondary organic
  real(kind=jprb), pointer :: vf_volc(:) => null()   ! volcanic continuous
  real(kind=jprb), pointer :: vf_vole(:) => null()   ! volcanic explosive
  real(kind=jprb), pointer :: vf_dmso(:) => null()   ! oceanic dms
  real(kind=jprb), pointer :: vf_aerdep(:) => null() ! dust emission potential 
  real(kind=jprb), pointer :: vf_aerlts(:) => null() ! dust lifting threshold speed 
  real(kind=jprb), pointer :: vf_aerscc(:) => null() ! dust soil clay content
  real(kind=jprb), pointer :: vf_tracflx(:) => null() ! trac emissions 1:ntrac  
  real(kind=jprb), pointer :: vf_chemflx(:) => null() ! chemistry emissions
  real(kind=jprb), pointer :: vf_chemdv(:) => null() ! chemistry deposition velocity
  real(kind=jprb), pointer :: vf_nudm(:) => null()   ! nudging mask
  ! Group VP=VCLIP: deep soil diagnostic fields
  real(kind=jprb), pointer :: vp_tpc(:) => null()
  real(kind=jprb), pointer :: vp_wpc(:) => null()
  ! Group VV=VCLIV: vegetation diagnostic fields
  real(kind=jprb), pointer :: vv_arg(:) => null() 
  real(kind=jprb), pointer :: vv_sab(:) => null() 
  real(kind=jprb), pointer :: vv_d2(:) => null() 
  real(kind=jprb), pointer :: vv_iveg(:) => null() 
  real(kind=jprb), pointer :: vv_rsmin(:) => null() 
  real(kind=jprb), pointer :: vv_lai(:) => null() 
  real(kind=jprb), pointer :: vv_hv(:) => null() 
  real(kind=jprb), pointer :: vv_z0h(:) => null() 
  real(kind=jprb), pointer :: vv_als(:) => null() 
  real(kind=jprb), pointer :: vv_alv(:) => null() 
  ! Group VN=VCLIN: cloudiness diagnostic predictors:
  real(kind=jprb), pointer :: vn_top(:) => null() 
  real(kind=jprb), pointer :: vn_bas(:) => null() 
  real(kind=jprb), pointer :: vn_acpr(:) => null() 
  real(kind=jprb), pointer :: vn_accpr(:) => null() 
  ! Group VH=VCLIH: convective cloud diagnostic fields
   real(kind=jprb), pointer :: vh_tcch(:) => null()
   real(kind=jprb), pointer :: vh_scch(:) => null()
   real(kind=jprb), pointer :: vh_bcch(:) => null()
   real(kind=jprb), pointer :: vh_pblh(:) => null()
   real(kind=jprb), pointer :: vh_spsh(:) => null()
   real(kind=jprb), pointer :: vh_qsh (:) => null()
  ! Group  VA=VCLIA: aerosol diagnostic fields
   real(kind=jprb), pointer :: va_sea(:) => null()
   real(kind=jprb), pointer :: va_lan(:) => null()
   real(kind=jprb), pointer :: va_soo(:) => null()
   real(kind=jprb), pointer :: va_des(:) => null()
   real(kind=jprb), pointer :: va_sul(:) => null()
   real(kind=jprb), pointer :: va_vol(:) => null()
  ! Group  VG=VCLIG: ice-coupler diagnostic fields
   real(kind=jprb), pointer :: vg_icfr(:) => null()
   real(kind=jprb), pointer :: vg_soup(:) => null()
   real(kind=jprb), pointer :: vg_irup(:) => null()
   real(kind=jprb), pointer :: vg_chss(:) => null()
   real(kind=jprb), pointer :: vg_evap(:) => null()
   real(kind=jprb), pointer :: vg_taux(:) => null()
   real(kind=jprb), pointer :: vg_tauy(:) => null()
  ! Group VC=VO3ABC: A,B and C (Climatological ozone profiles) diagnostic fields
   real(kind=jprb), pointer :: vc_a(:) => null()
   real(kind=jprb), pointer :: vc_b(:) => null()
   real(kind=jprb), pointer :: vc_c(:) => null()
  ! Group V2=VDIAGO2: 2-D climatological/diagnostic fields for an ocean mixed layer model (KPP)
   real(kind=jprb), pointer :: v2_ocdep(:) => null()
   real(kind=jprb), pointer :: v2_ustrc(:) => null()
   real(kind=jprb), pointer :: v2_vstrc(:) => null()
  ! * Group V3=VDIAGO3: 3-D climatological/diagnostic fields for an ocean mixed layer model (KPP):
   real(kind=jprb), pointer :: v3_difm(:,:)  => null()
   real(kind=jprb), pointer :: v3_dift(:,:)  => null()
   real(kind=jprb), pointer :: v3_difs(:,:)  => null()
   real(kind=jprb), pointer :: v3_advt(:,:)  => null()
   real(kind=jprb), pointer :: v3_advs(:,:)  => null()
   real(kind=jprb), pointer :: v3_tri0(:,:)  => null()
   real(kind=jprb), pointer :: v3_tri1(:,:)  => null()
   real(kind=jprb), pointer :: v3_swdk(:,:)  => null()
   real(kind=jprb), pointer :: v3_zo(:,:)  => null()
   real(kind=jprb), pointer :: v3_ho(:,:)  => null()
   real(kind=jprb), pointer :: v3_do(:,:)  => null()
   real(kind=jprb), pointer :: v3_ho_inv(:,:)  => null()
   real(kind=jprb), pointer :: v3_uoc(:,:)  => null()
   real(kind=jprb), pointer :: v3_voc(:,:)  => null()
   ! Group VD
   real(kind=jprb), pointer :: vd_lsp(:) => null() 
   real(kind=jprb), pointer :: vd_cp(:) => null() 
   real(kind=jprb), pointer :: vd_sf(:) => null() 
   real(kind=jprb), pointer :: vd_fzra(:) => null() 
   real(kind=jprb), pointer :: vd_bld(:) => null() 
   real(kind=jprb), pointer :: vd_sshf(:) => null() 
   real(kind=jprb), pointer :: vd_slhf(:) => null() 
   real(kind=jprb), pointer :: vd_nee(:) => null() 
   real(kind=jprb), pointer :: vd_gpp(:) => null() 
   real(kind=jprb), pointer :: vd_rec(:) => null() 
   real(kind=jprb), pointer :: vd_msl(:) => null() 
   real(kind=jprb), pointer :: vd_sp(:) => null() 
   real(kind=jprb), pointer :: vd_tcc(:) => null() 
   real(kind=jprb), pointer :: vd_10u(:) => null() 
   real(kind=jprb), pointer :: vd_10v(:) => null() 
   real(kind=jprb), pointer :: vd_2t(:) => null() 
   real(kind=jprb), pointer :: vd_2d(:) => null() 
   real(kind=jprb), pointer :: vd_ssr(:) => null() 
   real(kind=jprb), pointer :: vd_str(:) => null() 
   real(kind=jprb), pointer :: vd_tsr(:) => null() 
   real(kind=jprb), pointer :: vd_ttr(:) => null() 
   real(kind=jprb), pointer :: vd_ewss(:) => null() 
   real(kind=jprb), pointer :: vd_nsss(:) => null() 
   real(kind=jprb), pointer :: vd_e(:) => null() 
   real(kind=jprb), pointer :: vd_pev(:) => null() 
   real(kind=jprb), pointer :: vd_ccc(:) => null() 
   real(kind=jprb), pointer :: vd_lcc(:) => null() 
   real(kind=jprb), pointer :: vd_mcc(:) => null() 
   real(kind=jprb), pointer :: vd_hcc(:) => null() 
   real(kind=jprb), pointer :: vd_lgws(:) => null() 
   real(kind=jprb), pointer :: vd_mgws(:) => null() 
   real(kind=jprb), pointer :: vd_gwd(:) => null() 
   real(kind=jprb), pointer :: vd_mx2t(:) => null() 
   real(kind=jprb), pointer :: vd_mn2t(:) => null() 
   real(kind=jprb), pointer :: vd_mx2t6(:) => null() 
   real(kind=jprb), pointer :: vd_mn2t6(:) => null() 
   real(kind=jprb), pointer :: vd_ro(:) => null() 
   real(kind=jprb), pointer :: vd_sro(:) => null() 
   real(kind=jprb), pointer :: vd_ssro(:) => null() 
   real(kind=jprb), pointer :: vd_alb(:) => null() 
   real(kind=jprb), pointer :: vd_iewss(:) => null() 
   real(kind=jprb), pointer :: vd_insss(:) => null() 
   real(kind=jprb), pointer :: vd_isshf(:) => null() 
   real(kind=jprb), pointer :: vd_ie(:) => null() 
   real(kind=jprb), pointer :: vd_inee(:) => null() 
   real(kind=jprb), pointer :: vd_igpp(:) => null() 
   real(kind=jprb), pointer :: vd_irec(:) => null() 
   real(kind=jprb), pointer :: vd_csf(:) => null() 
   real(kind=jprb), pointer :: vd_lssf(:) => null() 
   real(kind=jprb), pointer :: vd_mxtpr(:) => null() 
   real(kind=jprb), pointer :: vd_mntpr(:) => null() 
   real(kind=jprb), pointer :: vd_mxtpr6(:) => null() 
   real(kind=jprb), pointer :: vd_mntpr6(:) => null() 
   real(kind=jprb), pointer :: vd_lsrr(:) => null() 
   real(kind=jprb), pointer :: vd_crr(:) => null() 
   real(kind=jprb), pointer :: vd_lssfr(:) => null() 
   real(kind=jprb), pointer :: vd_csfr(:) => null() 
   real(kind=jprb), pointer :: vd_ptype(:) => null() 
   real(kind=jprb), pointer :: vd_ilspf(:) => null() 
   real(kind=jprb), pointer :: vd_z0f(:) => null() 
   real(kind=jprb), pointer :: vd_lz0h(:) => null() 
   real(kind=jprb), pointer :: vd_tcw(:) => null() 
   real(kind=jprb), pointer :: vd_tcwv(:) => null() 
   real(kind=jprb), pointer :: vd_tclw(:) => null() 
   real(kind=jprb), pointer :: vd_tciw(:) => null() 
   real(kind=jprb), pointer :: vd_tcrw(:) => null() 
   real(kind=jprb), pointer :: vd_tcsw(:) => null() 
   real(kind=jprb), pointer :: vd_tcslw(:) => null() 
   real(kind=jprb), pointer :: vd_ssrd(:) => null() 
   real(kind=jprb), pointer :: vd_strd(:) => null() 
   real(kind=jprb), pointer :: vd_ssrdc(:) => null() 
   real(kind=jprb), pointer :: vd_strdc(:) => null() 
   real(kind=jprb), pointer :: vd_blh(:) => null() 
   real(kind=jprb), pointer :: vd_sund(:) => null() 
   real(kind=jprb), pointer :: vd_spar(:) => null() 
   real(kind=jprb), pointer :: vd_suvb(:) => null() 
   real(kind=jprb), pointer :: vd_sfdir(:) => null() 
   real(kind=jprb), pointer :: vd_scdir(:) => null() 
   real(kind=jprb), pointer :: vd_sdsrp(:) => null() 
   real(kind=jprb), pointer :: vd_cape(:) => null() 
   real(kind=jprb), pointer :: vd_capes(:) => null() 
   real(kind=jprb), pointer :: vd_tsrc(:) => null() 
   real(kind=jprb), pointer :: vd_ttrc(:) => null() 
   real(kind=jprb), pointer :: vd_ssrc(:) => null() 
   real(kind=jprb), pointer :: vd_strc(:) => null() 
   real(kind=jprb), pointer :: vd_es(:) => null() 
   real(kind=jprb), pointer :: vd_smlt(:) => null() 
   real(kind=jprb), pointer :: vd_10fg(:) => null() 
   real(kind=jprb), pointer :: vd_10fg6(:) => null() 
   real(kind=jprb), pointer :: vd_10fgcv(:) => null() 
   real(kind=jprb), pointer :: vd_i10fg(:) => null() 
   real(kind=jprb), pointer :: vd_lspf(:) => null() 
   real(kind=jprb), pointer :: vd_tco3(:) => null() 
   real(kind=jprb), pointer :: vd_vimd(:) => null() 
   real(kind=jprb), pointer :: vd_sparc(:) => null() 
   real(kind=jprb), pointer :: vd_stinc(:) => null() 
   real(kind=jprb), pointer :: vd_cbase(:) => null() 
   real(kind=jprb), pointer :: vd_0degl(:) => null() 
   real(kind=jprb), pointer :: vd_visih(:) => null() 
   real(kind=jprb), pointer :: vd_cin(:) => null() 
   real(kind=jprb), pointer :: vd_kindex(:) => null() 
   real(kind=jprb), pointer :: vd_ttindex(:) => null() 
   real(kind=jprb), pointer :: vd_cbasea(:) => null() 
   real(kind=jprb), pointer :: vd_ctopc(:) => null() 
   real(kind=jprb), pointer :: vd_ztwetb0(:) => null() 
   real(kind=jprb), pointer :: vd_ztwetb1(:) => null() 
   real(kind=jprb), pointer :: vd_tcghg(:) => null() 
   real(kind=jprb), pointer :: vd_tctrac(:) => null() 
   real(kind=jprb), pointer :: vd_tcchem(:) => null() 
   real(kind=jprb), pointer :: vd_100u(:) => null() 
   real(kind=jprb), pointer :: vd_100v(:) => null() 
   real(kind=jprb), pointer :: vd_zust(:) => null() 
   real(kind=jprb), pointer :: vd_10nu(:) => null() 
   real(kind=jprb), pointer :: vd_10nv(:) => null() 
   real(kind=jprb), pointer :: vd_dndzn(:) => null() 
   real(kind=jprb), pointer :: vd_dndza(:) => null() 
   real(kind=jprb), pointer :: vd_dctb(:) => null() 
   real(kind=jprb), pointer :: vd_tplb(:) => null() 
   real(kind=jprb), pointer :: vd_tplt(:) => null() 
   real(kind=jprb), pointer :: vd_odto(:) => null() 
   real(kind=jprb), pointer :: vd_odss(:) => null() 
   real(kind=jprb), pointer :: vd_oddu(:) => null() 
   real(kind=jprb), pointer :: vd_odom(:) => null() 
   real(kind=jprb), pointer :: vd_odbc(:) => null() 
   real(kind=jprb), pointer :: vd_odsu(:) => null() 
   real(kind=jprb), pointer :: vd_odto469(:) => null() 
   real(kind=jprb), pointer :: vd_odto670(:) => null() 
   real(kind=jprb), pointer :: vd_odto865(:) => null() 
   real(kind=jprb), pointer :: vd_odto1240(:) => null() 
   real(kind=jprb), pointer :: vd_odvfa(:) => null() 
   real(kind=jprb), pointer :: vd_odvsu(:) => null() 
   real(kind=jprb), pointer :: vd_aepm1(:) => null() 
   real(kind=jprb), pointer :: vd_aepm25(:) => null() 
   real(kind=jprb), pointer :: vd_aepm10(:) => null() 
   real(kind=jprb), pointer :: vd_uvbed(:) => null() 
   real(kind=jprb), pointer :: vd_uvbedcs(:) => null() 
   real(kind=jprb), pointer :: vd_litoti(:) => null() 
   real(kind=jprb), pointer :: vd_litota(:) => null() 
   real(kind=jprb), pointer :: vd_licgi(:) => null() 
   real(kind=jprb), pointer :: vd_licga(:) => null()

! * Group SM=SATSIM: (ECMWF) simulated satellite images:
   real(kind=jprb), pointer :: sm_clbt(:,:) => null()
   real(kind=jprb), pointer :: sm_csbt(:,:) => null()
   
  ! Group WS
  real(kind=jprb), pointer :: ws_char(:) => null() 
  real(kind=jprb), pointer :: ws_ustokes(:) => null() 
  real(kind=jprb), pointer :: ws_vstokes(:) => null() 
  real(kind=jprb), pointer :: ws_phioc(:) => null() 
  real(kind=jprb), pointer :: ws_phiaw(:) => null() 
  real(kind=jprb), pointer :: ws_tauoc(:) => null() 
  real(kind=jprb), pointer :: ws_emean(:) => null() 
  real(kind=jprb), pointer :: ws_fmean(:) => null() 
  ! Group VX
  real(kind=jprb), pointer :: vx_oro(:) => null() 
  real(kind=jprb), pointer :: vx_tsc(:) => null() 
  real(kind=jprb), pointer :: vx_pws(:) => null() 
  real(kind=jprb), pointer :: vx_pwp(:) => null() 
  real(kind=jprb), pointer :: vx_sno(:) => null() 
  real(kind=jprb), pointer :: vx_tpc(:) => null() 
  real(kind=jprb), pointer :: vx_sab(:) => null() 
  real(kind=jprb), pointer :: vx_xd2(:) => null() 
  real(kind=jprb), pointer :: vx_lsm(:) => null() 
  real(kind=jprb), pointer :: vx_iveg(:) => null() 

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
integer,parameter :: jpnumfids=3500
! (F2)
type type_field_id
!!$  integer(kind=jpim) :: u, v, div,vor,t, pd, vd, nhx, edot,vcasrs,rdlasr,&
!!$   & sgrtl,sgrtm,unl,unl_si,vnl,vnl_si,tnl,tnl_si,spnl,spnl_si,vwvnl,&
!!$   & vdnl_si,pdnl,pdnl_si,gw,curhs,cvrhs,ctrhs,csprhs,cspdrhs,csvdrhs,&
!!$   & cunl,cvnl,ctnl,cspnl,cvwvnl,cspdnl,cupt,cvpt,ctpt,cpdpt,cvdpt,dphi,nhxnl,cnhxnl,&
!!$    & q, o3, l, i, a, ghg, grg, aero, phys, s, r, g, h, lconv,iconv,rconv,sconv,&
!!$    & tke,tte,efb1,efb2,efb3,mxl,src,shtur,fqtur,fstur,cvv,cpf,spf,cvgq,&
!!$    & uom,ual,dom,dal,uen,unebh,rkth,rktqv,rktqc,&
!!$    & lrad,irad,rspec,pre, pref, delp, extra3d,ezdiag,&
!!$    & sp, csppt,dbbc,gws,spnl2,cspnl2,prehyds,u_mean,v_mean,orog, cori, gnordl, gnordm, ccc, lcc, mcc, hcc, tcc, &
!!$    & sb_q, sg_f, sg_a, sg_r, rr_t, rr_w, rr_ic, cl_tcls, &
!!$    & cl_hucls, x2_prwa, x2_prsn, vf_z0f, vf_albf, vf_emisf, vf_getrl, vf_lsm, vf_veg, vf_cvl, &
!!$    & vf_cvh, vf_tvl, vf_tvh, vf_lail, vf_laih, vf_soty, vf_ci, vf_ucur, vf_vcur, &
!!$    & vf_aluvp, vf_aluvd, vf_alnip, vf_alnid, &
!!$    & vv_arg, vv_sab, vv_hv, vv_z0h, vn_top, vn_bas, vn_acpr, vn_accpr, &
!!$    & ws_char, vd_10nu, vd_10nv, vd_upd, vd_z0f, vx_oro, vx_tsc, vx_sno, est, esn, et2, eh2, &
!!$    & ev1, ez, eh, vvel
! From GMV
integer :: u=1
integer :: v=2
integer :: div=3
integer :: vor=4
integer :: t=5
integer :: pd=6
integer :: vd=7
integer :: nhx=8
integer :: edot=9
integer :: vcasrs=10
integer :: rdlasr=11
integer :: sgrtl=12
integer :: sgrtm=13
integer :: unl=14
integer :: unl_si=15
integer :: vnl=16
integer :: vnl_si=17
integer :: tnl=18
integer :: tnl_si=19
integer :: spnl=20
integer :: spnl_si=21
integer :: vwvnl=22
integer :: vdnl_si=23
integer :: pdnl=24
integer :: pdnl_si=25
integer :: gw=26
integer :: curhs=27
integer :: cvrhs=28
integer :: ctrhs=29
integer :: csprhs=30
integer :: cspdrhs=31
integer :: csvdrhs=32
integer :: cunl=33
integer :: cvnl=34
integer :: ctnl=35
integer :: cspnl=36
integer :: cvwvnl=37
integer :: cspdnl=38
integer :: cupt=39
integer :: cvpt=40
integer :: ctpt=41
integer :: cpdpt=42
integer :: cvdpt=43
integer :: dphi=44
integer :: nhxnl=45
integer :: cnhxnl=46
! From gfl
integer :: q=47
integer :: o3=48 
integer :: l=49 
integer :: i=50 
integer :: a=51 
integer :: ghg=52 
integer :: grg=53 
integer :: aero=54 
integer :: phys=55 
integer :: s=56
integer :: r=57
integer :: g=58 
integer :: h=59 
integer :: lconv=60
integer :: iconv=61
integer :: rconv=62
integer :: sconv=63
integer :: tke=64
integer :: tte=65
integer :: efb1=66
integer :: efb2=67
integer :: efb3=68
integer :: mxl=69
integer :: src=70
integer :: shtur=71
integer :: fqtur=72
integer :: fstur=73
integer :: cvv=74
integer :: cpf=75
integer :: spf=76
integer :: cvgq=77
integer :: uom=78
integer :: ual=79
integer :: dom=80
integer :: dal=81
integer :: uen=82
integer :: unebh=83
integer :: rkth=84
integer :: rktqv=85
integer :: rktqc=86
integer :: lrad=87
integer :: irad=88
integer :: rspec=89
integer :: pre=90
integer :: pref=91 
integer :: delp=92 
integer :: extra3d=93
integer :: ezdiag=94
integer :: sp=95 
integer :: csppt=96
integer :: dbbc=97
integer :: gws=98
integer :: spnl2=99
integer :: cspnl2=100

! ky: sorry, I don't know the rule of numbering this
integer :: prehyds=999

integer :: u_mean=101
integer :: v_mean=102
integer :: orog=103
integer :: cori=104
integer :: gnordl=105 
integer :: gnordm=106
integer :: ccc=107 
integer :: lcc=108 
integer :: mcc=109 
integer :: hcc=110 
integer :: tcc=111
integer :: est=159
integer :: esn=160 
integer :: et2=161 
integer :: eh2=162 
integer :: ev1=163 
integer :: ez=164
integer :: eh=165 
integer :: vvel=166
  ! Surface (see surface_fields_mix.F90)
  ! Group SB
integer :: sb_q=1101
integer :: sb_t=1102
integer :: sb_tl=1103
  ! Group SG
integer :: sg_f=1201 
integer :: sg_a=1202
integer :: sg_r=1203
integer :: sg_t=1204
! Group SL
integer :: sl_lict=1301
integer :: sl_lmlt=1302
integer :: sl_ltlt=1303
integer :: sl_lblt=1304
integer :: sl_lshf=1305
integer :: sl_licd=1306
integer :: sl_lmld=1307
! Group RR
integer :: rr_t=1401
integer :: rr_w=1402
integer :: rr_fc=1403 
integer :: rr_ic=1404
integer :: rr_fp1=1405
!Group CL
integer :: cl_tcls=1501
integer :: cl_hucls=1502 
!Group OM
integer :: om_to=1601
integer :: om_so=1602
integer :: om_uo=1603
integer :: om_vo=1604
! Group EP
integer :: ep_ep=1701
! Group X2
integer :: x2_x2=1801
! Group CI
integer :: ci_ci=1901
! Group VF
integer :: vf_z0f=2001 
integer :: vf_albf=2002 
integer :: vf_emisf=2003
integer :: vf_getrl=2004 
integer :: vf_lsm=2005
integer :: vf_veg=2006
integer :: vf_vrlan=2007 
integer :: vf_vrldi=2008 
integer :: vf_sig=2009 
integer :: vf_albsf=2010
integer :: vf_lan=2011
integer :: vf_sst=2012 
integer :: vf_sss=2013 
integer :: vf_lz0h=2014 
integer :: vf_cvl=2015
integer :: vf_cvh=2016
integer :: vf_tvl=2017 
integer :: vf_tvh=2018 
integer :: vf_lail=2019
integer :: vf_laih=2020 
integer :: vf_soty=2021
integer :: vf_clk=2022
integer :: vf_dl=2023
integer :: vf_ci=2024 
integer :: vf_ucur=2025 
integer :: vf_vcur=2026
integer :: vf_z0rlf=2027
integer :: vf_co2o=2028
integer :: vf_co2b=2029
integer :: vf_co2a=2030
integer :: vf_co2f=2031
integer :: vf_cgpp=2032
integer :: vf_crec=2033
integer :: vf_ch4ag=2034
integer :: vf_ch4f=2035
integer :: vf_sdfor=2036
integer :: vf_aluvp=2037 
integer :: vf_aluvd=2038 
integer :: vf_alnip=2039
integer :: vf_alnid=2040
integer :: vf_fp1=2041    ! surface orography in the 2nd part of FULLPOS-927
integer :: vf_bcbf=2042   ! black carbon biogenic
integer :: vf_bcff=2043   ! black carbon fossil fuel
integer :: vf_bcgf=2044   ! black carbon gfed
integer :: vf_ombf=2045   ! organic matter biogenic
integer :: vf_omff=2046   ! organic matter fossil fuel
integer :: vf_omgf=2047   ! organic matter gfed
integer :: vf_injf=2048   ! height of maximum injection for biomass burning emissions
integer :: vf_so2l=2049   ! sulphate low-level 
integer :: vf_so2h=2050   ! sulphate higher-level 
integer :: vf_sogf=2051   ! sulphate gfed
integer :: vf_soa=2052    ! secondary organic
integer :: vf_volc=2053   ! volcanic continuous
integer :: vf_vole=2054   ! volcanic explosive
integer :: vf_dmso=2055   ! oceanic dms
integer :: vf_aerdep=2056 ! dust emission potential 
integer :: vf_aerlts=2057 ! dust lifting threshold speed 
integer :: vf_aerscc=2058 ! dust soil clay content
integer :: vf_tracflx=2059 ! trac emissions 1:ntrac  
integer :: vf_chemflx=2060 ! chemistry emissions
integer :: vf_chemdv=2061 ! chemistry deposition velocity
integer :: vf_nudm=2062   ! nudging mask
! * Group VP=VCLIP: deep soil diagnostic fields
integer :: vp_tpc=2101 ! climatological deep layer temperature
integer :: vp_wpc=2102 ! climatological deep layer moisture
! * Group VV=VCLIV: vegetation diagnostic fields:
integer :: vv_arg=2201
integer :: vv_sab=2202
integer :: vv_d2=2203
integer :: vv_iveg=2204
integer :: vv_rsmin=2205
integer :: vv_lai=2206
integer :: vv_hv=2207 
integer :: vv_z0h=2208 
integer :: vv_als=2209
integer :: vv_alv=2210
! * Group VN=VCLIN: cloudiness diagnostic predictors:
integer :: vn_top=2301
integer :: vn_bas=2302
integer :: vn_acpr=2303
integer :: vn_accpr=2304
! * Group VH=VCLIH: convective cloud diagnostic fields:
integer :: vh_tcch=2401
integer :: vh_scch=2402
integer :: vh_bcch=2403
integer :: vh_pblh=2404
integer :: vh_spsh=2405
integer :: vh_qsh =2406
! Group VA=VCLIA: aerosol diagnostic fields:
integer :: va_sea=2501
integer :: va_lan=2502
integer :: va_soo=2503
integer :: va_des=2504
integer :: va_sul=2505
integer :: va_vol=2506
! Group  VG=VCLIG: ice-coupler diagnostic fields
integer :: vg_icfr=2601
integer :: vg_soup=2602
integer :: vg_irup=2603
integer :: vg_chss=2604
integer :: vg_evap=2605
integer :: vg_taux=2606
integer :: vg_tauy=2607
!  Group VC=VO3ABC: A,B and C (Climatological ozone profiles) diagnostic fields
integer :: vc_a=2701
integer :: vc_b=2702
integer :: vc_c=2703
! Group V2=VDIAGO2: 2-D climatological/diagnostic fields for an ocean mixed layer model (KPP)
integer :: v2_ocdep=2801
integer :: v2_ustrc=2802
integer :: v2_vstrc=2803
! Group V3=VDIAGO3: 3-D climatological/diagnostic fields for an ocean mixed layer model (KPP):
integer :: v3_difm=2901
integer :: v3_dift=2902
integer :: v3_difs=2903
integer :: v3_advt=2904
integer :: v3_advs=2905
integer :: v3_tri0=2906
integer :: v3_tri1=2907
integer :: v3_swdk=2908
integer :: v3_zo=2909
integer :: v3_ho=2910
integer :: v3_do=2911
integer :: v3_ho_inv=2912
integer :: v3_uoc=2913
integer :: v3_voc=2914

! * Group VD=VDIAG: (ECMWF) diagnostic fields:
integer :: vd_lsp=3001
integer :: vd_cp=3002 
integer :: vd_sf=3003 
integer :: vd_fzra=3004 
integer :: vd_bld=3005 
integer :: vd_sshf=3006 
integer :: vd_slhf=3007 
integer :: vd_nee=3008 
integer :: vd_gpp=3009 
integer :: vd_rec=3010 
integer :: vd_msl=3011 
integer :: vd_sp=3012 
integer :: vd_tcc=3013 
integer :: vd_10u=3014 
integer :: vd_10v=3015 
integer :: vd_2t=3016 
integer :: vd_2d=3017 
integer :: vd_ssr=3018 
integer :: vd_str=3019 
integer :: vd_tsr=3020 
integer :: vd_ttr=3021
integer :: vd_ewss=3022 
integer :: vd_nsss=3023 
integer :: vd_e=3024 
integer :: vd_pev=3025 
integer :: vd_ccc=3026 
integer :: vd_lcc=3027 
integer :: vd_mcc=3028 
integer :: vd_hcc=3029 
integer :: vd_lgws=3030 
integer :: vd_mgws=3031 
integer :: vd_gwd=3032 
integer :: vd_mx2t=3033 
integer :: vd_mn2t=3034 
integer :: vd_mx2t6=3035 
integer :: vd_mn2t6=3036 
integer :: vd_ro=3037 
integer :: vd_sro=3038 
integer :: vd_ssro=3039 
integer :: vd_alb=3040 
integer :: vd_iewss=3041 
integer :: vd_insss=3042 
integer :: vd_isshf=3043 
integer :: vd_ie=3044 
integer :: vd_inee=3045 
integer :: vd_igpp=3046 
integer :: vd_irec=3047 
integer :: vd_csf=3048 
integer :: vd_lssf=3049 
integer :: vd_mxtpr=3050 
integer :: vd_mntpr=3051 
integer :: vd_mxtpr6=3052 
integer :: vd_mntpr6=3053 
integer :: vd_lsrr=3054 
integer :: vd_crr=3055 
integer :: vd_lssfr=3056 
integer :: vd_csfr=3057 
integer :: vd_ptype=3058 
integer :: vd_ilspf=3059 
integer :: vd_z0f=3060 
integer :: vd_lz0h=3061 
integer :: vd_tcw=3062 
integer :: vd_tcwv=3063 
integer :: vd_tclw=3064 
integer :: vd_tciw=3065 
integer :: vd_tcrw=3066 
integer :: vd_tcsw=3067 
integer :: vd_tcslw=3068 
integer :: vd_ssrd=3069
integer :: vd_strd=3070 
integer :: vd_ssrdc=3071 
integer :: vd_strdc=3072 
integer :: vd_blh=3073 
integer :: vd_sund=3074 
integer :: vd_spar=3075 
integer :: vd_suvb=3076 
integer :: vd_sfdir=3077 
integer :: vd_scdir=3078 
integer :: vd_sdsrp=3079 
integer :: vd_cape=3080
integer :: vd_capes=3081
integer :: vd_tsrc=3082 
integer :: vd_ttrc=3083 
integer :: vd_ssrc=3084 
integer :: vd_strc=3085 
integer :: vd_es=3086 
integer :: vd_smlt=3087 
integer :: vd_10fg=3088 
integer :: vd_10fg6=3089 
integer :: vd_10fgcv=3090 
integer :: vd_i10fg=3091 
integer :: vd_lspf=3092 
integer :: vd_tco3=3093 
integer :: vd_vimd=3094 
integer :: vd_sparc=3095 
integer :: vd_stinc=3096 
integer :: vd_cbase=3097 
integer :: vd_0degl=3098 
integer :: vd_visih=3099 
integer :: vd_cin=3100 
integer :: vd_kindex=3101 
integer :: vd_ttindex=3102 
integer :: vd_cbasea=3103 
integer :: vd_ctopc=3104 
integer :: vd_ztwetb0=3105 
integer :: vd_ztwetb1=3106 
integer :: vd_tcghg=3107 
integer :: vd_tctrac=3108 
integer :: vd_tcchem=3109 
integer :: vd_100u=3110 
integer :: vd_100v=3111 
integer :: vd_zust=3112 
integer :: vd_10nu=3113 
integer :: vd_10nv=3114 
integer :: vd_dndzn=3115 
integer :: vd_dndza=3116 
integer :: vd_dctb=3117 
integer :: vd_tplb=3118 
integer :: vd_tplt=3119 
integer :: vd_odto=3120 
integer :: vd_odss=3121 
integer :: vd_oddu=3122 
integer :: vd_odom=3123 
integer :: vd_odbc=3124 
integer :: vd_odsu=3125 
integer :: vd_odto469=3126 
integer :: vd_odto670=3127 
integer :: vd_odto865=3128 
integer :: vd_odto1240=3129 
integer :: vd_odvfa=3130 
integer :: vd_odvsu=3131 
integer :: vd_aepm1=3132 
integer :: vd_aepm25=3133 
integer :: vd_aepm10=3134 
integer :: vd_uvbed=3135 
integer :: vd_uvbedcs=3136 
integer :: vd_litoti=3137 
integer :: vd_litota=3138 
integer :: vd_licgi=3139 
integer :: vd_licga=3140 

! Group SM=SATSIM: (ECMWF) simulated satellite images
integer :: sm_clbt=3201
integer :: sm_csbt=3202

! Group WS=WAVES: surface prognostic quantities over sea (used by IFS)
integer :: ws_char=3301
integer :: ws_ustokes=3302
integer :: ws_vstokes=3303
integer :: ws_phioc=3304
integer :: ws_phiaw=3305
integer :: ws_tauoc=3306
integer :: ws_emean=3307
integer :: ws_fmean=3308

! * Group VX=VCLIX: auxilary climatological diagnostic fields:
integer :: vx_oro=3401
integer :: vx_tsc=3402
integer :: vx_pws=3403
integer :: vx_pwp=3404
integer :: vx_sno=3405
integer :: vx_tpc=3406
integer :: vx_sab=3407
integer :: vx_xd2=3408
integer :: vx_lsm=3409
integer :: vx_iveg=3410

end type type_field_id

! (F3)
!!$type(type_field_id), parameter :: fid=type_field_id(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,&
!!$  & 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,&
!!$  & 43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,70,71,&
!!$  & 72,73,74,75,76,77,78,79,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96,97,98,99,100,&
!!$  & 101,102,103,104,105,106,107,108,109,110,111,112,113,114,115,116,117,118,119,120,&
!!$  & 121,122,123,124,125,126,127,128,129,130,131,132,133,134,135,136,137,138,139,140,&
!!$  & 141,142,143,144,145,146,147,148,149,150,151,152,153,154,155,156,157,158,159,160,&
!!$  & 161,162,163,164,165,166)
type(type_field_id), parameter :: fid=type_field_id()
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
call set_fvar(metadata,fid%prehyds,'prehyds',1,d2none,'???',2)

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
call set_fvar(metadata,fid%sb_t,'sb_t',2,d2soil,'temperature (group SB=SOILB)',11)
call set_fvar(metadata,fid%sb_q,'sb_q',2,d2soil,'Liquid water content (group SB=SOILB)',11)
call set_fvar(metadata,fid%sb_tl,'sb_tl',2,d2soil,'ice water content (for MF)(group SB=SOILB)',11)
! Group SG
call set_fvar(metadata,fid%sg_f,'sg_f',1,d2none,'Content of surface snow (group SG=SNOWG)',12)
call set_fvar(metadata,fid%sg_a,'sg_a',1,d2none,'Snow albedo (group SG=SNOWG)',12)
call set_fvar(metadata,fid%sg_r,'sg_r',1,d2none,'Snow density (group SG=SNOWG)',12)
call set_fvar(metadata,fid%sg_t,'sg_t',1,d2none,'Total albedo (diagnostic for MF for LVGSN) (group SG=SNOWG)',12)
!Group SL
call set_fvar(metadata,fid%sl_lict,'sl_lict',1,d2none,'lake ice temperature',13)
call set_fvar(metadata,fid%sl_lmlt,'sl_lmlt',1,d2none,'lake mixed-layer temperature',13)
call set_fvar(metadata,fid%sl_ltlt,'sl_ltlt',1,d2none,'lake total layer temperature',13)
call set_fvar(metadata,fid%sl_lblt,'sl_lblt',1,d2none,'lake bottom layer temperature',13)
call set_fvar(metadata,fid%sl_lshf,'sl_lshf',1,d2none,'lake shape factor',13)
call set_fvar(metadata,fid%sl_licd,'sl_licd',1,d2none,'lake ice depth',13)
call set_fvar(metadata,fid%sl_lmld,'sl_lmld',1,d2none,'lake mixed-layer depth',13)

! Group RR
call set_fvar(metadata,fid%rr_t, 'rr_t', 1,d2none,'Skin temperature (Ts) (group RR=RESVR)',14)
call set_fvar(metadata,fid%rr_w, 'rr_w', 1,d2none,'Superficial reservoir water content (Ws) (group RR=RESVR)',14)
call set_fvar(metadata,fid%rr_fc,'rr_fc',1,d2none,'skin water content (Wl) at MF',14)
call set_fvar(metadata,fid%rr_ic,'rr_ic',1,d2none,'Superficial reservoir ice (group RR=RESVR)',14)
call set_fvar(metadata,fid%rr_fp1,'rr_fp1',1,d2none,'interpolated Ts for 2nd part of 927-FULLPOS',14)
! Group CL
call set_fvar(metadata,fid%cl_tcls, 'cl_tcls', 1,d2none,'2m temperature (group CL=CLS)',15)
call set_fvar(metadata,fid%cl_hucls,'cl_hucls',1,d2none,'2m humidity (group CL=CLS)',15)
! Group OM=OML
call set_fvar(metadata,fid%om_to, 'om_to', 1,d2none,'OML temperature',16)
call set_fvar(metadata,fid%om_to, 'om_so', 1,d2none,'OML salinity',16)
call set_fvar(metadata,fid%om_to, 'om_uo', 1,d2none,'OML U velocity',16)
call set_fvar(metadata,fid%om_to, 'om_vo', 1,d2none,'OML V velocity',16)
! Group EP
call set_fvar(metadata,fid%ep_ep,'ep_ep',1,d2none,'',17)
! Group X2
call set_fvar(metadata,fid%x2_x2,'x2_x2',1,d2none,'',18)
! Group CI
call set_fvar(metadata,fid%ci_ci,'ci_ci',1,d2none,'',19)
! Group VF
call set_fvar(metadata,fid%vf_z0f,  'vf_z0f',  1,d2none,'Gravity times surface roughness length (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_albf, 'vf_albf', 1,d2none,'Surface shortwave albedo (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_emisf,'vf_emisf',1,d2none,'Surface longwave emissivity (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_getrl,'vf_getrl',1,d2none,'Standard devaition of orography (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_lsm,  'vf_lsm',  1,d2none,'Land-sea mask (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_veg,  'vf_veg',  1,d2none,'Vegetation cover (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_vrlan,  'vf_vvrlan',  1,d2none,'anisotropy of the sub-grid scale orography',20)
call set_fvar(metadata,fid%vf_vrldi,  'vf_vvrldi',  1,d2none,'angle of the direction of orography with the x axis',20)
call set_fvar(metadata,fid%vf_sig,  'vf_sig',  1,d2none,'characteristic orographic slope',20)
call set_fvar(metadata,fid%vf_albsf,  'vf_albsf',  1,d2none,'soil shortwave albedo',20)
call set_fvar(metadata,fid%vf_lan,  'vf_lan',  1,d2none,'fraction of land',20)
call set_fvar(metadata,fid%vf_sst,  'vf_sst',  1,d2none,'(open) sea surface temperature',20)
call set_fvar(metadata,fid%vf_sss,  'vf_sss',  1,d2none,'sea surface salinity',20)
call set_fvar(metadata,fid%vf_lz0h,  'vf_lz0h',  1,d2none,'logarithm of roughness length for heat',20)
call set_fvar(metadata,fid%vf_cvl,  'vf_cvl',  1,d2none,'Low vegetation cover (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_cvh,  'vf_cvh',  1,d2none,'High vegetation cover (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_tvl,  'vf_tvl',  1,d2none,'Low vegetation type (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_tvh,  'vf_tvh',  1,d2none,'High vegetation type (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_lail, 'vf_lail', 1,d2none,'Low vegetation LAI (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_laih, 'vf_laih', 1,d2none,'High vegetation LAI (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_soty, 'vf_soty', 1,d2none,'Soil type (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_clk,  'vf_clk',  1,d2none,'lake cover',20)
call set_fvar(metadata,fid%vf_dl,   'vf_dl',  1,d2none, 'lake depth',20)
call set_fvar(metadata,fid%vf_ci,   'vf_ci',   1,d2none,'Sea ice fraction (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_ucur, 'vf_ucur', 1,d2none,'U-component of the ocean current (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_vcur, 'vf_vcur', 1,d2none,'V-component of the ocean current (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_z0rlf,'vf_z0rlf',1,d2none,'gravity * vegetation roughness length',20)
call set_fvar(metadata,fid%vf_co2o,'vf_co2o',1,d2none,'oceanic CO2 flux',20)
call set_fvar(metadata,fid%vf_co2b,'vf_co2b',1,d2none,'biosphere CO2 flux',20)
call set_fvar(metadata,fid%vf_co2a,'vf_co2a',1,d2none,'anthropogenic CO2 flux',20)
call set_fvar(metadata,fid%vf_co2f,'vf_co2f',1,d2none,'CO2 fire emissions',20)
call set_fvar(metadata,fid%vf_cgpp,'vf_cgpp',1,d2none,'GPP bias correction factor',20)
call set_fvar(metadata,fid%vf_crec,'vf_crec',1,d2none,'REC bias correction factor',20)
call set_fvar(metadata,fid%vf_ch4ag,'vf_ch4ag',1,d2none,'CH4 surface fluxes - aggregated field',20)
call set_fvar(metadata,fid%vf_ch4f,'vf_ch4f',1,d2none,'CH4 fire emissions',20)
call set_fvar(metadata,fid%vf_sdfor,'vf_sdfor',1,d2none,'SD filtered orography',20)
call set_fvar(metadata,fid%vf_aluvp,'vf_aluvp',1,d2none,'MODIS-derived parallel albedo for shortwave radiation (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_aluvd,'vf_aluvd',1,d2none,'MODIS-derived diffuse albedo for shortwave radiation (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_alnip,'vf_alnip',1,d2none,'MODIS-derived parallel albedo for longwave radiation (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_alnid,'vf_alnid',1,d2none,'MODIS-derived diffuse albedo for longwave radiation  (group VF=VARSF)',20)
call set_fvar(metadata,fid%vf_fp1 ,   'vf_fp1',1,d2none,' surface orography in the 2nd part of fullpos-927',20)
call set_fvar(metadata,fid%vf_bcbf ,  'vf_bcbf',1,d2none,' black carbon biogenic',20)
call set_fvar(metadata,fid%vf_bcff ,  'vf_bcff',1,d2none,' black carbon fossil fuel',20)
call set_fvar(metadata,fid%vf_bcgf ,  'vf_bcgf',1,d2none,' black carbon gfed',20)
call set_fvar(metadata,fid%vf_ombf ,  'vf_ombf',1,d2none,' organic matter biogenic',20)
call set_fvar(metadata,fid%vf_omff ,  'vf_omff',1,d2none,' organic matter fossil fuel',20)
call set_fvar(metadata,fid%vf_omgf ,  'vf_omgf',1,d2none,' organic matter gfed',20)
call set_fvar(metadata,fid%vf_injf ,  'vf_injf',1,d2none,' height of maximum injection for biomass burning emissions',20)
call set_fvar(metadata,fid%vf_so2l ,  'vf_so2l',1,d2none,' sulphate low-level ',20)
call set_fvar(metadata,fid%vf_so2h ,  'vf_so2h',1,d2none,' sulphate higher-level ',20)
call set_fvar(metadata,fid%vf_sogf ,  'vf_sogf',1,d2none,' sulphate gfed',20)
call set_fvar(metadata,fid%vf_soa  ,  'vf_soa',1,d2none,' secondary organic',20)
call set_fvar(metadata,fid%vf_volc ,  'vf_volc',1,d2none,' volcanic continuous',20)
call set_fvar(metadata,fid%vf_vole ,  'vf_vole',1,d2none,' volcanic explosive',20)
call set_fvar(metadata,fid%vf_dmso ,  'vf_dmso',1,d2none,' oceanic dms',20)
call set_fvar(metadata,fid%vf_aerdep, 'vf_aerdep',1,d2none,' dust emission potential',20) 
call set_fvar(metadata,fid%vf_aerlts,'vf_aerlts',1,d2none,' dust lifting threshold speed ',20)
call set_fvar(metadata,fid%vf_aerscc, 'vf_aerscc',1,d2none,' dust soil clay content',20)
call set_fvar(metadata,fid%vf_tracflx, 'vf_tracflx',1,d2none,' trac emissions 1:ntrac',20)  
call set_fvar(metadata,fid%vf_chemflx, 'vf_chemflx',1,d2none,' chemistry emissions',20)
call set_fvar(metadata,fid%vf_chemdv, 'vf_chemdv',1,d2none,' chemistry deposition velocity',20)
call set_fvar(metadata,fid%vf_nudm,   'vf_nudm ',1,d2none,' nudging mask',20)
! Group VP
call set_fvar(metadata,fid%vp_tpc,   'vp_tpc',1,d2none,'climatological deep layer temperature',21)
call set_fvar(metadata,fid%vp_wpc,   'vp_wpc',1,d2none,'climatological deep layer moisture',21)

! Group VV=VCLIV: vegetation diagnostic fields
call set_fvar(metadata,fid%vv_arg,  'vv_arg',1,d2none,'Silt percentage within soil (group VV=VCLIV)',22)
call set_fvar(metadata,fid%vv_sab,  'vv_sab',1,d2none,'Percentage of sand within the soil (group VV=VCLIV)',22)
call set_fvar(metadata,fid%vv_d2,   'vv_d2',1,d2none,'soil depth',22)
call set_fvar(metadata,fid%vv_iveg, 'vv_iveg',1,d2none,'type of vegetation',22)
call set_fvar(metadata,fid%vv_rsmin,'vv_rsmin',1,d2none,'stomatal minimum resistance',22)
call set_fvar(metadata,fid%vv_lai,  'vv_lai',1,d2none,'leaf area index',22)
call set_fvar(metadata,fid%vv_hv,   'vv_hv', 1,d2none,'Resistance to evapotranspiration (group VV=VCLIV)',22)
call set_fvar(metadata,fid%vv_z0h,  'vv_z0h',1,d2none,'Gravity times roughness length for heat (group VV=VCLIV)',22)
call set_fvar(metadata,fid%vv_als,  'vv_als',1,d2none,'albedo of bare ground',22)
call set_fvar(metadata,fid%vv_alv,  'vv_alv',1,d2none,'albedo of vegetation',22)
! Group VN
call set_fvar(metadata,fid%vn_top,'vn_top',1,d2none,'index of convective cloud top (group VN=VCLIN)',23)
call set_fvar(metadata,fid%vn_bas,'vn_bas',1,d2none,'index of convective cloud base (group VN=VCLIN)',23)
call set_fvar(metadata,fid%vn_acpr,'vn_acpr',1,d2none,'averaged cumulative precipitation (group VN=VCLIN)',23)
call set_fvar(metadata,fid%vn_accpr,'vn_accpr',1,d2none,'accumulated total precipitation for assimilation (group VN=VCLIN)',23)
! Group VH
call set_fvar(metadata,fid%vh_tcch,'vh_tcch',1,d2none,'total convective cloudiness',24)
call set_fvar(metadata,fid%vh_scch,'vh_scch',1,d2none,'convective cloud summit',24)
call set_fvar(metadata,fid%vh_bcch,'vh_bcch',1,d2none,'convective cloud base',24)
call set_fvar(metadata,fid%vh_pblh,'vh_pblh',1,d2none,'PBL height',24)
call set_fvar(metadata,fid%vh_spsh,'vh_spsh',1,d2none,'variable for prognostic convection scheme (ALARO)',24)
call set_fvar(metadata,fid%vh_qsh,'vh_qsh',1,d2none,'surface moisture historic variable (used by TOUCANS)',24)
! Group VA
call set_fvar(metadata,fid%va_sea,'va_sea',1,d2none,'aerosol: sea',25)
call set_fvar(metadata,fid%va_lan,'va_lan',1,d2none,'aerosol: land',25)
call set_fvar(metadata,fid%va_soo,'va_soo',1,d2none,'aerosol: soot',25)
call set_fvar(metadata,fid%va_des,'va_des',1,d2none,'aerosol: desert',25)
call set_fvar(metadata,fid%va_sul,'va_sul',1,d2none,'aerosol: sulfate',25)
call set_fvar(metadata,fid%va_vol,'va_vol',1,d2none,'aerosol: volcano',25)
! Group VG
call set_fvar(metadata,fid%vg_icfr,'vg_icfr',1,d2none,'sea-ice fraction',26)
call set_fvar(metadata,fid%vg_soup,'vg_soup',1,d2none,'upward solar flux over sea-ice',26)
call set_fvar(metadata,fid%vg_irup,'vg_irup',1,d2none,'upward IR flux over sea-ice',26)
call set_fvar(metadata,fid%vg_chss,'vg_chss',1,d2none,'sensible heat over sea-ice',26)
call set_fvar(metadata,fid%vg_evap,'vg_evap',1,d2none,'evaporation over sea-ice',26)
call set_fvar(metadata,fid%vg_taux,'vg_taux',1,d2none,'U-component of stress over sea-ice',26)
call set_fvar(metadata,fid%vg_tauy,'vg_tauy',1,d2none,'V-component of stress over sea-ice',26)
! Group VC
call set_fvar(metadata,fid%vc_a,'vc_a',1,d2none,'A climatological ozone profile',27)
call set_fvar(metadata,fid%vc_b,'vc_b',1,d2none,'B climatological ozone profile',27)
call set_fvar(metadata,fid%vc_c,'vc_c',1,d2none,'C climatological ozone profile',27)
! Group V2
call set_fvar(metadata,fid%v2_ocdep,'v2_ocdep',1,d2none,'bottom layer depth',28)
call set_fvar(metadata,fid%v2_ustrc,'v2_ustrc',1,d2none,'taux clim.',28)
call set_fvar(metadata,fid%v2_vstrc,'v2_vstrc',1,d2none,'tauy clim.',28)
! Group V3 
call set_fvar(metadata,fid%v3_difm,'v3_difm',1,d2none,'viscosity',29)
call set_fvar(metadata,fid%v3_dift,'v3_dift',1,d2none,'diff. coef. of temp',29)
call set_fvar(metadata,fid%v3_difs,'v3_difs',1,d2none,'diff. coef. of salinity',29)
call set_fvar(metadata,fid%v3_advt,'v3_advt',1,d2none,'correction term for temp.',29)
call set_fvar(metadata,fid%v3_advs,'v3_advs',1,d2none,'correction term for sal.',29)
call set_fvar(metadata,fid%v3_tri0,'v3_tri0',1,d2none,'coef. for solving matrix.',29)
call set_fvar(metadata,fid%v3_tri1,'v3_tri1',1,d2none,'coef. for solving matrix.',29)
call set_fvar(metadata,fid%v3_swdk,'v3_swdk',1,d2none,'radiation term',29)
call set_fvar(metadata,fid%v3_zo,'v3_zo',1,d2none,'depth of layer',29)
call set_fvar(metadata,fid%v3_ho,'v3_ho',1,d2none,'depth of interface layer',29)
call set_fvar(metadata,fid%v3_do,'v3_do',1,d2none,' layer thickness',29)
call set_fvar(metadata,fid%v3_ho_inv,'v3_ho_inv',1,d2none,'1 / YHO',29)
call set_fvar(metadata,fid%v3_uoc,'v3_uoc',1,d2none,'U velocity clim.',29)
call set_fvar(metadata,fid%v3_voc,'v3_voc',1,d2none,'V velocity clim.',29)

! Group VD
call set_fvar(metadata,fid%vd_lsp,'vd_lsp',1,d2none,'',30)
call set_fvar(metadata,fid%vd_cp,'vd_cp',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sf,'vd_sf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_fzra,'vd_fzra',1,d2none,'',30)
call set_fvar(metadata,fid%vd_bld,'vd_bld',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sshf,'vd_sshf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_slhf,'vd_slhf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_nee,'vd_nee',1,d2none,'',30)
call set_fvar(metadata,fid%vd_gpp,'vd_gpp',1,d2none,'',30)
call set_fvar(metadata,fid%vd_rec,'vd_rec',1,d2none,'',30)
call set_fvar(metadata,fid%vd_msl,'vd_msl',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sp,'vd_sp',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcc,'vd_tcc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_10u,'vd_10u',1,d2none,'',30)
call set_fvar(metadata,fid%vd_10v,'vd_10v',1,d2none,'',30)
call set_fvar(metadata,fid%vd_2t,'vd_2t',1,d2none,'',30)
call set_fvar(metadata,fid%vd_2d,'vd_2d',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ssr,'vd_ssr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_str,'vd_str',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tsr,'vd_tsr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ttr,'vd_ttr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ewss,'vd_ewss',1,d2none,'',30)
call set_fvar(metadata,fid%vd_nsss,'vd_nsss',1,d2none,'',30)
call set_fvar(metadata,fid%vd_e,'vd_e',1,d2none,'',30)
call set_fvar(metadata,fid%vd_pev,'vd_pev',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ccc,'vd_ccc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_lcc,'vd_lcc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mcc,'vd_mcc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_hcc,'vd_hcc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_lgws,'vd_lgws',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mgws,'vd_mgws',1,d2none,'',30)
call set_fvar(metadata,fid%vd_gwd,'vd_gwd',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mx2t,'vd_mx2t',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mn2t,'vd_mn2t',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mx2t6,'vd_mx2t6',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mn2t6,'vd_mn2t6',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ro,'vd_ro',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sro,'vd_sro',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ssro,'vd_ssro',1,d2none,'',30)
call set_fvar(metadata,fid%vd_alb,'vd_alb',1,d2none,'',30)
call set_fvar(metadata,fid%vd_iewss,'vd_iewss',1,d2none,'',30)
call set_fvar(metadata,fid%vd_insss,'vd_insss',1,d2none,'',30)
call set_fvar(metadata,fid%vd_isshf,'vd_isshf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ie,'vd_ie',1,d2none,'',30)
call set_fvar(metadata,fid%vd_inee,'vd_inee',1,d2none,'',30)
call set_fvar(metadata,fid%vd_igpp,'vd_igpp',1,d2none,'',30)
call set_fvar(metadata,fid%vd_irec,'vd_irec',1,d2none,'',30)
call set_fvar(metadata,fid%vd_csf,'vd_csf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_lssf,'vd_lssf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mxtpr,'vd_mxtpr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mntpr,'vd_mntpr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mxtpr6,'vd_mxtpr6',1,d2none,'',30)
call set_fvar(metadata,fid%vd_mntpr6,'vd_mntpr6',1,d2none,'',30)
call set_fvar(metadata,fid%vd_lsrr,'vd_lsrr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_crr,'vd_crr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_lssfr,'vd_lssfr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_csfr,'vd_csfr',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ptype,'vd_ptype',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ilspf,'vd_ilspf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_z0f,'vd_z0f',1,d2none,'',30)
call set_fvar(metadata,fid%vd_lz0h,'vd_lz0h',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcw,'vd_tcw',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcwv,'vd_tcwv',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tclw,'vd_tclw',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tciw,'vd_tciw',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcrw,'vd_tcrw',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcsw,'vd_tcsw',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcslw,'vd_tcslw',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ssrd,'vd_ssrd',1,d2none,'',30)
call set_fvar(metadata,fid%vd_strd,'vd_strd',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ssrdc,'vd_ssrdc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_strdc,'vd_strdc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_blh,'vd_blh',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sund,'vd_sund',1,d2none,'',30)
call set_fvar(metadata,fid%vd_spar,'vd_spar',1,d2none,'',30)
call set_fvar(metadata,fid%vd_suvb,'vd_suvb',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sfdir,'vd_sfdir',1,d2none,'',30)
call set_fvar(metadata,fid%vd_scdir,'vd_scdir',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sdsrp,'vd_sdsrp',1,d2none,'',30)
call set_fvar(metadata,fid%vd_cape,'vd_cape',1,d2none,'',30)
call set_fvar(metadata,fid%vd_capes,'vd_capes',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tsrc,'vd_tsrc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ttrc,'vd_ttrc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ssrc,'vd_ssrc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_strc,'vd_strc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_es,'vd_es',1,d2none,'',30)
call set_fvar(metadata,fid%vd_smlt,'vd_smlt',1,d2none,'',30)
call set_fvar(metadata,fid%vd_10fg,'vd_10fg',1,d2none,'',30)
call set_fvar(metadata,fid%vd_10fg6,'vd_10fg6',1,d2none,'',30)
call set_fvar(metadata,fid%vd_10fgcv,'vd_10fgcv',1,d2none,'',30)
call set_fvar(metadata,fid%vd_i10fg,'vd_i10fg',1,d2none,'',30)
call set_fvar(metadata,fid%vd_lspf,'vd_lspf',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tco3,'vd_tco3',1,d2none,'',30)
call set_fvar(metadata,fid%vd_vimd,'vd_vimd',1,d2none,'',30)
call set_fvar(metadata,fid%vd_sparc,'vd_sparc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_stinc,'vd_stinc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_cbase,'vd_cbase',1,d2none,'',30)
call set_fvar(metadata,fid%vd_0degl,'vd_0degl',1,d2none,'',30)
call set_fvar(metadata,fid%vd_visih,'vd_visih',1,d2none,'',30)
call set_fvar(metadata,fid%vd_cin,'vd_cin',1,d2none,'',30)
call set_fvar(metadata,fid%vd_kindex,'vd_kindex',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ttindex,'vd_ttindex',1,d2none,'',30)
call set_fvar(metadata,fid%vd_cbasea,'vd_cbasea',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ctopc,'vd_ctopc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ztwetb0,'vd_ztwetb0',1,d2none,'',30)
call set_fvar(metadata,fid%vd_ztwetb1,'vd_ztwetb1',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcghg,'vd_tcghg',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tctrac,'vd_tctrac',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tcchem,'vd_tcchem',1,d2none,'',30)
call set_fvar(metadata,fid%vd_100u,'vd_100u',1,d2none,'',30)
call set_fvar(metadata,fid%vd_100v,'vd_100v',1,d2none,'',30)
call set_fvar(metadata,fid%vd_zust,'vd_zust',1,d2none,'',30)
call set_fvar(metadata,fid%vd_10nu,'vd_10nu',1,d2none,'',30)
call set_fvar(metadata,fid%vd_10nv,'vd_10nv',1,d2none,'',30)
call set_fvar(metadata,fid%vd_dndzn,'vd_dndzn',1,d2none,'',30)
call set_fvar(metadata,fid%vd_dndza,'vd_dndza',1,d2none,'',30)
call set_fvar(metadata,fid%vd_dctb,'vd_dctb',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tplb,'vd_tplb',1,d2none,'',30)
call set_fvar(metadata,fid%vd_tplt,'vd_tplt',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odto,'vd_odto',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odss,'vd_odss',1,d2none,'',30)
call set_fvar(metadata,fid%vd_oddu,'vd_oddu',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odom,'vd_odom',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odbc,'vd_odbc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odsu,'vd_odsu',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odto469,'vd_odto469',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odto670,'vd_odto670',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odto865,'vd_odto865',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odto1240,'vd_odto1240',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odvfa,'vd_odvfa',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odvsu,'vd_odvsu',1,d2none,'',30)
call set_fvar(metadata,fid%vd_aepm1,'vd_aepm1',1,d2none,'',30)
call set_fvar(metadata,fid%vd_aepm25,'vd_aepm25',1,d2none,'',30)
call set_fvar(metadata,fid%vd_aepm10,'vd_aepm10',1,d2none,'',30)
call set_fvar(metadata,fid%vd_uvbed,'vd_uvbed',1,d2none,'',30)
call set_fvar(metadata,fid%vd_uvbedcs,'vd_uvbedcs',1,d2none,'',30)
call set_fvar(metadata,fid%vd_litoti,'vd_litoti',1,d2none,'',30)
call set_fvar(metadata,fid%vd_litota,'vd_litota',1,d2none,'',30)
call set_fvar(metadata,fid%vd_licgi,'vd_licgi',1,d2none,'',30)
call set_fvar(metadata,fid%vd_licga,'vd_licga',1,d2none,'',30)

! Group SM
call set_fvar(metadata,fid%sm_clbt,'sm_clbt',1,d2none,'Cloudy brightness temperature',32)
call set_fvar(metadata,fid%sm_csbt,'sm_csbt',1,d2none,'Clear-sky brightness temperature',32)


! Group WS
call set_fvar(metadata,fid%ws_char,'ws_char',1,d2none,'Charnock parameter as modified by the wave model ',33)
call set_fvar(metadata,fid%ws_ustokes,'ws_ustokes',1,d2none,'U-component of the surface Stokes drift',33)
call set_fvar(metadata,fid%ws_vstokes,'ws_vstokes',1,d2none,'V-component of the surface Stokes drift',33)
call set_fvar(metadata,fid%ws_phioc,'ws_phioc',1,d2none,'Energy flux to ocean',33)
call set_fvar(metadata,fid%ws_phiaw,'ws_phiaw',1,d2none,'Energy flux to ocean waves',33)
call set_fvar(metadata,fid%ws_tauoc,'ws_tauoc',1,d2none,'Momentum flux to ocean',33)
call set_fvar(metadata,fid%ws_emean,'ws_emean',1,d2none,'Wave variance',33)
call set_fvar(metadata,fid%ws_fmean,'ws_fmean',1,d2none,'Wave mean frequency',33)

! Group VX
call set_fvar(metadata,fid%vx_oro,'vx_oro',1,d2none,'Climatological surface geopotential (group VX=VCLIX)',34)
call set_fvar(metadata,fid%vx_tsc,'vx_tsc',1,d2none,'climatological surface temperature',34)
call set_fvar(metadata,fid%vx_pws,'vx_pws',1,d2none,'climatological surface max. prop. moisture',34)
call set_fvar(metadata,fid%vx_pwp,'vx_pwp',1,d2none,'climatological deep soil max. prop. moisture',34)
call set_fvar(metadata,fid%vx_sno,'vx_sno',1,d2none,'Climatological snow cover (group VX=VCLIX)',34)
call set_fvar(metadata,fid%vx_tpc,'vx_tpc',1,d2none,'climatological deep soil temperature',34)
call set_fvar(metadata,fid%vx_sab,'vx_sab',1,d2none,'climatologic percentage of sand within the soil',34)
call set_fvar(metadata,fid%vx_xd2,'vx_xd2',1,d2none,'climatologic soil depth',34)
call set_fvar(metadata,fid%vx_lsm,'vx_lsm',1,d2none,'climatologic land sea mask',34)
call set_fvar(metadata,fid%vx_iveg,'vx_iveg',1,d2none,'climatologic type of vegetation',34)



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
case(fid%prehyds)
  this%prehyds  => p1d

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
case(fid%sb_t)
  this%sb_t  => p2d
case(fid%sb_q)
  this%sb_q  => p2d
case(fid%sb_tl)
  this%sb_tl  => p2d

! Group SG
case(fid%sg_f)
  this%sg_f  => p1d
case(fid%sg_a)
  this%sg_a  => p1d
case(fid%sg_r)
  this%sg_r  => p1d
case(fid%sg_t)
  this%sg_t  => p1d

! Group SL
case(fid%sl_lict)
  this%sl_lict  => p1d
case(fid%sl_lmlt)
  this%sl_lmlt  => p1d
case(fid%sl_ltlt)
  this%sl_ltlt  => p1d
case(fid%sl_lblt)
  this%sl_lblt  => p1d
case(fid%sl_lshf)
  this%sl_lshf  => p1d
case(fid%sl_licd)
  this%sl_licd  => p1d
case(fid%sl_lmld)
  this%sl_lmld  => p1d

! Group RR
case(fid%rr_t)
  this%rr_t  => p1d
case(fid%rr_w)
  this%rr_w  => p1d
case(fid%rr_fc)
  this%rr_fc => p1d
case(fid%rr_ic)
  this%rr_ic => p1d
case(fid%rr_fp1)
  this%rr_fp1 => p1d

! Group CL
case(fid%cl_tcls)
  this%cl_tcls  => p1d
case(fid%cl_hucls)
  this%cl_hucls  => p1d

! Group OM
case(fid%om_to)
  this%om_to  => p1d
case(fid%om_so)
  this%om_so  => p1d
case(fid%om_uo)
  this%om_uo  => p1d
case(fid%om_vo)
  this%om_vo  => p1d

! Group EP
case(fid%ep_ep)
  this%ep_ep  => p2d

! Group X2
case(fid%x2_x2)
  this%x2_x2  => p2d

! Group CI
case(fid%ci_ci)
  this%ci_ci  => p2d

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
case(fid%vf_vrlan)
  this%vf_vrlan  => p1d
case(fid%vf_vrldi)
  this%vf_vrldi  => p1d
case(fid%vf_sig)
  this%vf_sig  => p1d
case(fid%vf_albsf)
  this%vf_albsf  => p1d
case(fid%vf_lan)
  this%vf_lan  => p1d
case(fid%vf_sst)
  this%vf_sst  => p1d
case(fid%vf_sss)
  this%vf_sss => p1d
case(fid%vf_lz0h)
  this%vf_lz0h  => p1d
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
case(fid%vf_clk)
  this%vf_clk  => p1d
case(fid%vf_dl)
  this%vf_dl  => p1d
case(fid%vf_ci)
  this%vf_ci  => p1d
case(fid%vf_ucur)
  this%vf_ucur  => p1d
case(fid%vf_vcur)
  this%vf_vcur  => p1d
case(fid%vf_z0rlf)
  this%vf_z0rlf  => p1d
case(fid%vf_co2o)
  this%vf_co2o  => p1d
case(fid%vf_co2b)
  this%vf_co2b  => p1d
case(fid%vf_co2a)
  this%vf_co2a  => p1d
case(fid%vf_co2f)
  this%vf_co2f  => p1d
case(fid%vf_cgpp)
  this%vf_cgpp  => p1d
case(fid%vf_crec)
  this%vf_crec  => p1d
case(fid%vf_ch4ag)
  this%vf_ch4ag  => p1d
case(fid%vf_ch4f)
  this%vf_ch4f  => p1d
case(fid%vf_sdfor)
  this%vf_sdfor  => p1d
case(fid%vf_aluvp)
  this%vf_aluvp  => p1d
case(fid%vf_aluvd)
  this%vf_aluvd  => p1d
case(fid%vf_alnip)
  this%vf_alnip  => p1d
case(fid%vf_alnid)
  this%vf_alnid  => p1d
case(fid%vf_fp1)
  this%vf_fp1  => p1d
case(fid%vf_bcbf)
  this%vf_bcbf  => p1d
case(fid%vf_bcff)
  this%vf_bcff  => p1d
case(fid%vf_bcgf)
  this%vf_bcgf  => p1d
case(fid%vf_ombf)
  this%vf_ombf  => p1d
case(fid%vf_omff)
  this%vf_omff  => p1d
case(fid%vf_omgf)
  this%vf_omgf  => p1d
case(fid%vf_injf)
  this%vf_injf  => p1d
case(fid%vf_so2l)
  this%vf_so2l  => p1d
case(fid%vf_so2h)
  this%vf_so2h  => p1d
case(fid%vf_sogf)
  this%vf_sogf  => p1d
case(fid%vf_soa)
  this%vf_soa  => p1d
case(fid%vf_volc)
  this%vf_volc  => p1d
case(fid%vf_vole)
  this%vf_vole  => p1d
case(fid%vf_dmso)
  this%vf_dmso  => p1d
case(fid%vf_aerdep)
  this%vf_aerdep  => p1d
case(fid%vf_aerlts)
  this%vf_aerlts  => p1d
case(fid%vf_aerscc)
  this%vf_aerscc  => p1d
case(fid%vf_tracflx)
  this%vf_tracflx  => p1d
case(fid%vf_chemflx)
  this%vf_chemflx  => p1d
case(fid%vf_chemdv)
  this%vf_chemdv  => p1d
case(fid%vf_nudm)
  this%vf_nudm  => p1d

! Group VP
case(fid%vp_tpc)
  this%vp_tpc  => p1d
case(fid%vp_wpc)
  this%vp_wpc  => p1d


! Group VV
case(fid%vv_arg)
  this%vv_arg  => p1d
case(fid%vv_sab)
  this%vv_sab  => p1d
case(fid%vv_d2)
  this%vv_d2  => p1d
case(fid%vv_iveg)
  this%vv_iveg  => p1d
case(fid%vv_rsmin)
  this%vv_rsmin  => p1d
case(fid%vv_lai)
  this%vv_lai  => p1d
case(fid%vv_hv)
  this%vv_hv  => p1d
case(fid%vv_z0h)
  this%vv_z0h  => p1d
case(fid%vv_als)
  this%vv_als  => p1d
case(fid%vv_alv)
  this%vv_alv  => p1d

! Group VN
case(fid%vn_top)
  this%vn_top  => p1d
case(fid%vn_bas)
  this%vn_bas  => p1d
case(fid%vn_acpr)
  this%vn_acpr  => p1d
case(fid%vn_accpr)
  this%vn_accpr  => p1d
! Group VH
case(fid%vh_tcch)
  this%vh_tcch  => p1d
case(fid%vh_scch)
  this%vh_scch  => p1d
case(fid%vh_bcch)
  this%vh_bcch  => p1d
case(fid%vh_pblh)
  this%vh_pblh  => p1d
case(fid%vh_spsh)
  this%vh_spsh  => p1d
case(fid%vh_qsh)
  this%vh_qsh  => p1d
! Group VA
case(fid%va_sea)
  this%va_sea  => p1d
case(fid%va_lan)
  this%va_lan  => p1d
case(fid%va_soo)
  this%va_soo  => p1d
case(fid%va_des)
  this%va_des  => p1d
case(fid%va_sul)
  this%va_sul  => p1d
case(fid%va_vol)
  this%va_vol  => p1d

! Group VG
case(fid%vg_icfr)
  this%vg_icfr  => p1d
case(fid%vg_soup)
  this%vg_soup  => p1d
case(fid%vg_irup)
  this%vg_irup  => p1d
case(fid%vg_chss)
  this%vg_chss  => p1d
case(fid%vg_evap)
  this%vg_evap  => p1d
case(fid%vg_taux)
  this%vg_taux  => p1d
case(fid%vg_tauy)
  this%vg_tauy  => p1d

! Group VC
case(fid%vc_a)
  this%vc_a  => p1d
case(fid%vc_b)
  this%vc_b  => p1d
case(fid%vc_c)
  this%vc_c  => p1d

! Group V2
case(fid%v2_ocdep)
  this%v2_ocdep  => p1d
case(fid%v2_ustrc)
  this%v2_ustrc  => p1d
case(fid%v2_vstrc)
  this%v2_vstrc  => p1d

! Group V3
case(fid%v3_difm)
  this%v3_difm  => p2d
case(fid%v3_dift)
  this%v3_dift  => p2d
case(fid%v3_difs)
  this%v3_difs  => p2d
case(fid%v3_advt)
  this%v3_advt  => p2d
case(fid%v3_advs)
  this%v3_advs  => p2d
case(fid%v3_tri0)
  this%v3_tri0  => p2d
case(fid%v3_tri1)
  this%v3_tri1  => p2d
case(fid%v3_swdk)
  this%v3_swdk  => p2d
case(fid%v3_zo)
  this%v3_zo  => p2d
case(fid%v3_ho)
  this%v3_ho  => p2d
case(fid%v3_do)
  this%v3_do  => p2d
case(fid%v3_ho_inv)
  this%v3_ho_inv  => p2d
case(fid%v3_uoc)
  this%v3_uoc  => p2d
case(fid%v3_voc)
  this%v3_voc  => p2d

! Group WS
case(fid%ws_char)
  this%ws_char  => p1d
case(fid%ws_ustokes)
  this%ws_ustokes  => p1d
case(fid%ws_vstokes)
  this%ws_vstokes  => p1d
case(fid%ws_phioc)
  this%ws_phioc  => p1d
case(fid%ws_phiaw)
  this%ws_phiaw  => p1d
case(fid%ws_tauoc)
  this%ws_tauoc  => p1d
case(fid%ws_emean)
  this%ws_emean  => p1d
case(fid%ws_fmean)
  this%ws_fmean  => p1d

! Group VD
case(fid%vd_lsp)
  this%vd_lsp  => p1d
case(fid%vd_cp)
  this%vd_cp  => p1d
case(fid%vd_sf)
  this%vd_sf  => p1d
case(fid%vd_fzra)
  this%vd_fzra  => p1d
case(fid%vd_bld)
  this%vd_bld  => p1d
case(fid%vd_sshf)
  this%vd_sshf  => p1d
case(fid%vd_slhf)
  this%vd_slhf  => p1d
case(fid%vd_nee)
  this%vd_nee  => p1d
case(fid%vd_gpp)
  this%vd_gpp  => p1d
case(fid%vd_rec)
  this%vd_rec  => p1d
case(fid%vd_msl)
  this%vd_msl  => p1d
case(fid%vd_sp)
  this%vd_sp  => p1d
case(fid%vd_tcc)
  this%vd_tcc  => p1d
case(fid%vd_10u)
  this%vd_10u  => p1d
case(fid%vd_10v)
  this%vd_10v  => p1d
case(fid%vd_2t)
  this%vd_2t  => p1d
case(fid%vd_2d)
  this%vd_2d  => p1d
case(fid%vd_ssr)
  this%vd_ssr  => p1d
case(fid%vd_str)
  this%vd_str  => p1d
case(fid%vd_tsr)
  this%vd_tsr  => p1d
case(fid%vd_ttr)
  this%vd_ttr  => p1d
case(fid%vd_ewss)
  this%vd_ewss  => p1d
case(fid%vd_nsss)
  this%vd_nsss  => p1d
case(fid%vd_e)
  this%vd_e  => p1d
case(fid%vd_pev)
  this%vd_pev  => p1d
case(fid%vd_ccc)
  this%vd_ccc  => p1d
case(fid%vd_lcc)
  this%vd_lcc  => p1d
case(fid%vd_mcc)
  this%vd_mcc  => p1d
case(fid%vd_hcc)
  this%vd_hcc  => p1d
case(fid%vd_lgws)
  this%vd_lgws  => p1d
case(fid%vd_mgws)
  this%vd_mgws  => p1d
case(fid%vd_gwd)
  this%vd_gwd  => p1d
case(fid%vd_mx2t)
  this%vd_mx2t  => p1d
case(fid%vd_mn2t)
  this%vd_mn2t  => p1d
case(fid%vd_mx2t6)
  this%vd_mx2t6  => p1d
case(fid%vd_mn2t6)
  this%vd_mn2t6  => p1d
case(fid%vd_ro)
  this%vd_ro  => p1d
case(fid%vd_sro)
  this%vd_sro  => p1d
case(fid%vd_ssro)
  this%vd_ssro  => p1d
case(fid%vd_alb)
  this%vd_alb  => p1d
case(fid%vd_iewss)
  this%vd_iewss  => p1d
case(fid%vd_insss)
  this%vd_insss  => p1d
case(fid%vd_isshf)
  this%vd_isshf  => p1d
case(fid%vd_ie)
  this%vd_ie  => p1d
case(fid%vd_inee)
  this%vd_inee  => p1d
case(fid%vd_igpp)
  this%vd_igpp  => p1d
case(fid%vd_irec)
  this%vd_irec  => p1d
case(fid%vd_csf)
  this%vd_csf  => p1d
case(fid%vd_lssf)
  this%vd_lssf  => p1d
case(fid%vd_mxtpr)
  this%vd_mxtpr  => p1d
case(fid%vd_mntpr)
  this%vd_mntpr  => p1d
case(fid%vd_mxtpr6)
  this%vd_mxtpr6  => p1d
case(fid%vd_mntpr6)
  this%vd_mntpr6  => p1d
case(fid%vd_lsrr)
  this%vd_lsrr  => p1d
case(fid%vd_crr)
  this%vd_crr  => p1d
case(fid%vd_lssfr)
  this%vd_lssfr  => p1d
case(fid%vd_csfr)
  this%vd_csfr  => p1d
case(fid%vd_ptype)
  this%vd_ptype  => p1d
case(fid%vd_ilspf)
  this%vd_ilspf  => p1d
case(fid%vd_z0f)
  this%vd_z0f  => p1d
case(fid%vd_lz0h)
  this%vd_lz0h  => p1d
case(fid%vd_tcw)
  this%vd_tcw  => p1d
case(fid%vd_tcwv)
  this%vd_tcwv  => p1d
case(fid%vd_tclw)
  this%vd_tclw  => p1d
case(fid%vd_tciw)
  this%vd_tciw  => p1d
case(fid%vd_tcrw)
  this%vd_tcrw  => p1d
case(fid%vd_tcsw)
  this%vd_tcsw  => p1d
case(fid%vd_tcslw)
  this%vd_tcslw  => p1d
case(fid%vd_ssrd)
  this%vd_ssrd  => p1d
case(fid%vd_strd)
  this%vd_strd  => p1d
case(fid%vd_ssrdc)
  this%vd_ssrdc  => p1d
case(fid%vd_strdc)
  this%vd_strdc  => p1d
case(fid%vd_blh)
  this%vd_blh  => p1d
case(fid%vd_sund)
  this%vd_sund  => p1d
case(fid%vd_spar)
  this%vd_spar  => p1d
case(fid%vd_suvb)
  this%vd_suvb  => p1d
case(fid%vd_sfdir)
  this%vd_sfdir  => p1d
case(fid%vd_scdir)
  this%vd_scdir  => p1d
case(fid%vd_sdsrp)
  this%vd_sdsrp  => p1d
case(fid%vd_cape)
  this%vd_cape  => p1d
case(fid%vd_capes)
  this%vd_capes  => p1d
case(fid%vd_tsrc)
  this%vd_tsrc  => p1d
case(fid%vd_ttrc)
  this%vd_ttrc  => p1d
case(fid%vd_ssrc)
  this%vd_ssrc  => p1d
case(fid%vd_strc)
  this%vd_strc  => p1d
case(fid%vd_es)
  this%vd_es  => p1d
case(fid%vd_smlt)
  this%vd_smlt  => p1d
case(fid%vd_10fg)
  this%vd_10fg  => p1d
case(fid%vd_10fg6)
  this%vd_10fg6  => p1d
case(fid%vd_10fgcv)
  this%vd_10fgcv  => p1d
case(fid%vd_i10fg)
  this%vd_i10fg  => p1d
case(fid%vd_lspf)
  this%vd_lspf  => p1d
case(fid%vd_tco3)
  this%vd_tco3  => p1d
case(fid%vd_vimd)
  this%vd_vimd  => p1d
case(fid%vd_sparc)
  this%vd_sparc  => p1d
case(fid%vd_stinc)
  this%vd_stinc  => p1d
case(fid%vd_cbase)
  this%vd_cbase  => p1d
case(fid%vd_0degl)
  this%vd_0degl  => p1d
case(fid%vd_visih)
  this%vd_visih  => p1d
case(fid%vd_cin)
  this%vd_cin  => p1d
case(fid%vd_kindex)
  this%vd_kindex  => p1d
case(fid%vd_ttindex)
  this%vd_ttindex  => p1d
case(fid%vd_cbasea)
  this%vd_cbasea  => p1d
case(fid%vd_ctopc)
  this%vd_ctopc  => p1d
case(fid%vd_ztwetb0)
  this%vd_ztwetb0  => p1d
case(fid%vd_ztwetb1)
  this%vd_ztwetb1  => p1d
case(fid%vd_tcghg)
  this%vd_tcghg  => p1d
case(fid%vd_tctrac)
  this%vd_tctrac  => p1d
case(fid%vd_tcchem)
  this%vd_tcchem  => p1d
case(fid%vd_100u)
  this%vd_100u  => p1d
case(fid%vd_100v)
  this%vd_100v  => p1d
case(fid%vd_zust)
  this%vd_zust  => p1d
case(fid%vd_10nu)
  this%vd_10nu  => p1d
case(fid%vd_10nv)
  this%vd_10nv  => p1d
case(fid%vd_dndzn)
  this%vd_dndzn  => p1d
case(fid%vd_dndza)
  this%vd_dndza  => p1d
case(fid%vd_dctb)
  this%vd_dctb  => p1d
case(fid%vd_tplb)
  this%vd_tplb  => p1d
case(fid%vd_tplt)
  this%vd_tplt  => p1d
case(fid%vd_odto)
  this%vd_odto  => p1d
case(fid%vd_odss)
  this%vd_odss  => p1d
case(fid%vd_oddu)
  this%vd_oddu  => p1d
case(fid%vd_odom)
  this%vd_odom  => p1d
case(fid%vd_odbc)
  this%vd_odbc  => p1d
case(fid%vd_odsu)
  this%vd_odsu  => p1d
case(fid%vd_odto469)
  this%vd_odto469  => p1d
case(fid%vd_odto670)
  this%vd_odto670  => p1d
case(fid%vd_odto865)
  this%vd_odto865  => p1d
case(fid%vd_odto1240)
  this%vd_odto1240  => p1d
case(fid%vd_odvfa)
  this%vd_odvfa  => p1d
case(fid%vd_odvsu)
  this%vd_odvsu  => p1d
case(fid%vd_aepm1)
  this%vd_aepm1  => p1d
case(fid%vd_aepm25)
  this%vd_aepm25  => p1d
case(fid%vd_aepm10)
  this%vd_aepm10  => p1d
case(fid%vd_uvbed)
  this%vd_uvbed  => p1d
case(fid%vd_uvbedcs)
  this%vd_uvbedcs  => p1d
case(fid%vd_litoti)
  this%vd_litoti  => p1d
case(fid%vd_litota)
  this%vd_litota  => p1d
case(fid%vd_licgi)
  this%vd_licgi  => p1d
case(fid%vd_licga)
  this%vd_licga  => p1d

! Group SM
case(fid%sm_clbt)
  this%sm_clbt  => p2d
case(fid%sm_csbt)
  this%sm_csbt  => p2d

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

