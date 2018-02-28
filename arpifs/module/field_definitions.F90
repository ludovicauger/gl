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

use field_definitions_base, only: set_fvar, type_fvar, field_access_base, field_metadata_base, jp_name_max_len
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
  real(kind=jprb), pointer :: vcasrs(:,:) => null() ! ky: obsolete field (deep-layer models pruned)
  real(kind=jprb), pointer :: rdlasr(:,:) => null() ! ky: obsolete field (deep-layer models pruned)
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
  real(kind=jprb), pointer :: vf_fp1(:) => null()     ! surface orography in the 2nd part of FULLPOS-927
  real(kind=jprb), pointer :: vf_bcbf(:) => null()    ! black carbon biogenic
  real(kind=jprb), pointer :: vf_bcff(:) => null()    ! black carbon fossil fuel
  real(kind=jprb), pointer :: vf_bcgf(:) => null()    ! black carbon gfed
  real(kind=jprb), pointer :: vf_ombf(:) => null()    ! organic matter biogenic
  real(kind=jprb), pointer :: vf_omff(:) => null()    ! organic matter fossil fuel
  real(kind=jprb), pointer :: vf_omgf(:) => null()    ! organic matter gfed
  real(kind=jprb), pointer :: vf_injf(:) => null()    ! height of maximum injection for biomass burning emissions
  real(kind=jprb), pointer :: vf_so2l(:) => null()    ! sulphate low-level 
  real(kind=jprb), pointer :: vf_so2h(:) => null()    ! sulphate higher-level 
  real(kind=jprb), pointer :: vf_so2dd(:) => null()   ! sulphate dry dep velocity
  real(kind=jprb), pointer :: vf_sogf(:) => null()    ! sulphate gfed
  real(kind=jprb), pointer :: vf_soa(:) => null()     ! secondary organic
  real(kind=jprb), pointer :: vf_volc(:) => null()    ! volcanic continuous
  real(kind=jprb), pointer :: vf_vole(:) => null()    ! volcanic explosive
  real(kind=jprb), pointer :: vf_dmso(:) => null()    ! oceanic DMS
  real(kind=jprb), pointer :: vf_soaco(:) => null()   ! SOA from CO
  real(kind=jprb), pointer :: vf_volcalti(:) => null()! altitude of volcanoes
  real(kind=jprb), pointer :: vf_fca1(:) => null()    ! fraction of calcite over dust 1st bin
  real(kind=jprb), pointer :: vf_fca2(:) => null()    ! fraction of calcite over dust 2st bin
  real(kind=jprb), pointer :: vf_aerdep(:) => null()  ! dust emission potential 
  real(kind=jprb), pointer :: vf_aerlts(:) => null()  ! dust lifting threshold speed 
  real(kind=jprb), pointer :: vf_aerscc(:) => null()  ! dust soil clay content
  real(kind=jprb), pointer :: vf_chemflx(:) => null() ! chemistry emissions
  real(kind=jprb), pointer :: vf_chemdv(:) => null()  ! chemistry deposition velocity
  real(kind=jprb), pointer :: vf_nudm(:) => null()    ! nudging mask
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
  real(kind=jprb), pointer :: vn_accpr5(:) => null() 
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
   real(kind=jprb), pointer :: vd_tpr(:) => null() 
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
   real(kind=jprb), pointer :: vd_tcchem(:) => null() 
   real(kind=jprb), pointer :: vd_aerodiag(:,:) => null() 
   real(kind=jprb), pointer :: vd_aero_wvl_diag(:,:) => null() 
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
   real(kind=jprb), pointer :: vd_odss(:) => null() 
   real(kind=jprb), pointer :: vd_oddu(:) => null() 
   real(kind=jprb), pointer :: vd_odom(:) => null() 
   real(kind=jprb), pointer :: vd_odbc(:) => null() 
   real(kind=jprb), pointer :: vd_odsu(:) => null() 
   real(kind=jprb), pointer :: vd_odni(:) => null() 
   real(kind=jprb), pointer :: vd_odam(:) => null() 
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
  real(kind=jprb), pointer :: vx_arg(:) => null() 
  real(kind=jprb), pointer :: vx_rsmin(:) => null() 
  real(kind=jprb), pointer :: vx_lai(:) => null() 
  real(kind=jprb), pointer :: vx_veg(:) => null() 

  ! * Group VK=VCLIK: Convective cloud pseudo-historic fields:
   real(kind=jprb), pointer :: vk_udgro(:) => null()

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
integer(kind=jpim),parameter :: jpnumfids=3600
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
integer(kind=jpim) :: u=1
integer(kind=jpim) :: v=2
integer(kind=jpim) :: div=3
integer(kind=jpim) :: vor=4
integer(kind=jpim) :: t=5
integer(kind=jpim) :: pd=6
integer(kind=jpim) :: vd=7
integer(kind=jpim) :: nhx=8
integer(kind=jpim) :: edot=9
! ky: GMV fields VCASRS and RDLASR (containing a/r) have been pruned, but how to renumber fields?
integer(kind=jpim) :: vcasrs=10 ! ky: obsolete field (deep-layer models pruned)
integer(kind=jpim) :: rdlasr=11 ! ky: obsolete field (deep-layer models pruned)
! -----------------------------------------------------------------------------------------------
integer(kind=jpim) :: sgrtl=12
integer(kind=jpim) :: sgrtm=13
integer(kind=jpim) :: unl=14
integer(kind=jpim) :: unl_si=15
integer(kind=jpim) :: vnl=16
integer(kind=jpim) :: vnl_si=17
integer(kind=jpim) :: tnl=18
integer(kind=jpim) :: tnl_si=19
integer(kind=jpim) :: spnl=20
integer(kind=jpim) :: spnl_si=21
integer(kind=jpim) :: vwvnl=22
integer(kind=jpim) :: vdnl_si=23
integer(kind=jpim) :: pdnl=24
integer(kind=jpim) :: pdnl_si=25
integer(kind=jpim) :: gw=26
integer(kind=jpim) :: curhs=27
integer(kind=jpim) :: cvrhs=28
integer(kind=jpim) :: ctrhs=29
integer(kind=jpim) :: csprhs=30
integer(kind=jpim) :: cspdrhs=31
integer(kind=jpim) :: csvdrhs=32
integer(kind=jpim) :: cunl=33
integer(kind=jpim) :: cvnl=34
integer(kind=jpim) :: ctnl=35
integer(kind=jpim) :: cspnl=36
integer(kind=jpim) :: cvwvnl=37
integer(kind=jpim) :: cspdnl=38
integer(kind=jpim) :: cupt=39
integer(kind=jpim) :: cvpt=40
integer(kind=jpim) :: ctpt=41
integer(kind=jpim) :: cpdpt=42
integer(kind=jpim) :: cvdpt=43
integer(kind=jpim) :: dphi=44
integer(kind=jpim) :: nhxnl=45
integer(kind=jpim) :: cnhxnl=46
! From gfl
integer(kind=jpim) :: q=47
integer(kind=jpim) :: o3=48 
integer(kind=jpim) :: l=49 
integer(kind=jpim) :: i=50 
integer(kind=jpim) :: a=51 
!integer(kind=jpim) :: ghg=52   ! }
!integer(kind=jpim) :: chem=53  ! } Split into 4xxx
!integer(kind=jpim) :: aero=54  ! }
integer(kind=jpim) :: phys=55 
integer(kind=jpim) :: s=56
integer(kind=jpim) :: r=57
integer(kind=jpim) :: g=58 
integer(kind=jpim) :: h=59 
integer(kind=jpim) :: lconv=60
integer(kind=jpim) :: iconv=61
integer(kind=jpim) :: rconv=62
integer(kind=jpim) :: sconv=63
integer(kind=jpim) :: tke=64
integer(kind=jpim) :: tte=65
integer(kind=jpim) :: efb1=66
integer(kind=jpim) :: efb2=67
integer(kind=jpim) :: efb3=68
integer(kind=jpim) :: mxl=69
integer(kind=jpim) :: src=70
integer(kind=jpim) :: shtur=71
integer(kind=jpim) :: fqtur=72
integer(kind=jpim) :: fstur=73
integer(kind=jpim) :: cvv=74
integer(kind=jpim) :: cpf=75
integer(kind=jpim) :: spf=76
integer(kind=jpim) :: cvgq=77
integer(kind=jpim) :: uom=78
integer(kind=jpim) :: ual=79
integer(kind=jpim) :: dom=80
integer(kind=jpim) :: dal=81
integer(kind=jpim) :: uen=82
integer(kind=jpim) :: unebh=83
integer(kind=jpim) :: rkth=84
integer(kind=jpim) :: rktqv=85
integer(kind=jpim) :: rktqc=86
integer(kind=jpim) :: lrad=87
integer(kind=jpim) :: irad=88
integer(kind=jpim) :: rspec=89
integer(kind=jpim) :: pre=90
integer(kind=jpim) :: pref=91 
integer(kind=jpim) :: delp=92 
integer(kind=jpim) :: extra3d=93
integer(kind=jpim) :: ezdiag=94
integer(kind=jpim) :: sp=95 
integer(kind=jpim) :: csppt=96
integer(kind=jpim) :: dbbc=97
integer(kind=jpim) :: gws=98
integer(kind=jpim) :: spnl2=99
integer(kind=jpim) :: cspnl2=100
integer(kind=jpim) :: u_mean=101
integer(kind=jpim) :: v_mean=102
integer(kind=jpim) :: orog=103
integer(kind=jpim) :: cori=104
integer(kind=jpim) :: gnordl=105 
integer(kind=jpim) :: gnordm=106
integer(kind=jpim) :: ccc=107 
integer(kind=jpim) :: lcc=108 
integer(kind=jpim) :: mcc=109 
integer(kind=jpim) :: hcc=110 
integer(kind=jpim) :: tcc=111
integer(kind=jpim) :: est=159
integer(kind=jpim) :: esn=160 
integer(kind=jpim) :: et2=161 
integer(kind=jpim) :: eh2=162 
integer(kind=jpim) :: ev1=163 
integer(kind=jpim) :: ez=164
integer(kind=jpim) :: eh=165 
integer(kind=jpim) :: vvel=166

! ky: sorry, I don't know the rule of numbering this
integer(kind=jpim) :: prehyds=999
! * Dynamically-assigned COMPO 3D fields
integer(kind=jpim) :: compo_3d_first = 1001
integer(kind=jpim) :: compo_3d_last = 1100

  ! Surface (see surface_fields_mix.F90)
  ! Group SB
integer(kind=jpim) :: sb_q=1101
integer(kind=jpim) :: sb_t=1102
integer(kind=jpim) :: sb_tl=1103
  ! Group SG
integer(kind=jpim) :: sg_f=1201 
integer(kind=jpim) :: sg_a=1202
integer(kind=jpim) :: sg_r=1203
integer(kind=jpim) :: sg_t=1204
! Group SL
integer(kind=jpim) :: sl_lict=1301
integer(kind=jpim) :: sl_lmlt=1302
integer(kind=jpim) :: sl_ltlt=1303
integer(kind=jpim) :: sl_lblt=1304
integer(kind=jpim) :: sl_lshf=1305
integer(kind=jpim) :: sl_licd=1306
integer(kind=jpim) :: sl_lmld=1307
! Group RR
integer(kind=jpim) :: rr_t=1401
integer(kind=jpim) :: rr_w=1402
integer(kind=jpim) :: rr_fc=1403 
integer(kind=jpim) :: rr_ic=1404
integer(kind=jpim) :: rr_fp1=1405
!Group CL
integer(kind=jpim) :: cl_tcls=1501
integer(kind=jpim) :: cl_hucls=1502 
!Group OM
integer(kind=jpim) :: om_to=1601
integer(kind=jpim) :: om_so=1602
integer(kind=jpim) :: om_uo=1603
integer(kind=jpim) :: om_vo=1604
! Group EP
integer(kind=jpim) :: ep_ep=1701
! Group X2
integer(kind=jpim) :: x2_x2=1801
! Group CI
integer(kind=jpim) :: ci_ci=1901
! Group VF
integer(kind=jpim) :: vf_z0f=2001 
integer(kind=jpim) :: vf_albf=2002 
integer(kind=jpim) :: vf_emisf=2003
integer(kind=jpim) :: vf_getrl=2004 
integer(kind=jpim) :: vf_lsm=2005
integer(kind=jpim) :: vf_veg=2006
integer(kind=jpim) :: vf_vrlan=2007 
integer(kind=jpim) :: vf_vrldi=2008 
integer(kind=jpim) :: vf_sig=2009 
integer(kind=jpim) :: vf_albsf=2010
integer(kind=jpim) :: vf_lan=2011
integer(kind=jpim) :: vf_sst=2012 
integer(kind=jpim) :: vf_sss=2013 
integer(kind=jpim) :: vf_lz0h=2014 
integer(kind=jpim) :: vf_cvl=2015
integer(kind=jpim) :: vf_cvh=2016
integer(kind=jpim) :: vf_tvl=2017 
integer(kind=jpim) :: vf_tvh=2018 
integer(kind=jpim) :: vf_lail=2019
integer(kind=jpim) :: vf_laih=2020 
integer(kind=jpim) :: vf_soty=2021
integer(kind=jpim) :: vf_clk=2022
integer(kind=jpim) :: vf_dl=2023
integer(kind=jpim) :: vf_ci=2024 
integer(kind=jpim) :: vf_ucur=2025 
integer(kind=jpim) :: vf_vcur=2026
integer(kind=jpim) :: vf_z0rlf=2027
integer(kind=jpim) :: vf_co2o=2028
integer(kind=jpim) :: vf_co2b=2029
integer(kind=jpim) :: vf_co2a=2030
integer(kind=jpim) :: vf_co2f=2031
integer(kind=jpim) :: vf_cgpp=2032
integer(kind=jpim) :: vf_crec=2033
integer(kind=jpim) :: vf_ch4ag=2034
integer(kind=jpim) :: vf_ch4f=2035
integer(kind=jpim) :: vf_sdfor=2036
integer(kind=jpim) :: vf_aluvp=2037 
integer(kind=jpim) :: vf_aluvd=2038 
integer(kind=jpim) :: vf_alnip=2039
integer(kind=jpim) :: vf_alnid=2040
integer(kind=jpim) :: vf_fp1=2041     ! surface orography in the 2nd part of FULLPOS-927
integer(kind=jpim) :: vf_bcbf=2042    ! black carbon biogenic
integer(kind=jpim) :: vf_bcff=2043    ! black carbon fossil fuel
integer(kind=jpim) :: vf_bcgf=2044    ! black carbon gfed
integer(kind=jpim) :: vf_ombf=2045    ! organic matter biogenic
integer(kind=jpim) :: vf_omff=2046    ! organic matter fossil fuel
integer(kind=jpim) :: vf_omgf=2047    ! organic matter gfed
integer(kind=jpim) :: vf_injf=2048    ! height of maximum injection for biomass burning emissions
integer(kind=jpim) :: vf_so2l=2049    ! sulphate low-level 
integer(kind=jpim) :: vf_so2h=2050    ! sulphate higher-level 
integer(kind=jpim) :: vf_so2dd=2051   ! sulphate dry dep velocity
integer(kind=jpim) :: vf_sogf=2052    ! sulphate gfed
integer(kind=jpim) :: vf_soa=2053     ! secondary organic
integer(kind=jpim) :: vf_volc=2054    ! volcanic continuous
integer(kind=jpim) :: vf_vole=2055    ! volcanic explosive
integer(kind=jpim) :: vf_dmso=2056    ! oceanic dms
integer(kind=jpim) :: vf_soaco=2057   ! soa from co
integer(kind=jpim) :: vf_volcalti=2058! altitude of volcanoes
integer(kind=jpim) :: vf_fca1=2059    ! fraction of calcite over dust 1st bin
integer(kind=jpim) :: vf_fca2=2060    ! fraction of calcite over dust 2st bin
integer(kind=jpim) :: vf_aerdep=2061  ! dust emission potential 
integer(kind=jpim) :: vf_aerlts=2062  ! dust lifting threshold speed 
integer(kind=jpim) :: vf_aerscc=2063  ! dust soil clay content
integer(kind=jpim) :: vf_chemflx=2064 ! chemistry emissions
integer(kind=jpim) :: vf_chemdv=2065  ! chemistry deposition velocity
integer(kind=jpim) :: vf_nudm=2066    ! nudging mask
! * Group VP=VCLIP: deep soil diagnostic fields
integer(kind=jpim) :: vp_tpc=2101 ! climatological deep layer temperature
integer(kind=jpim) :: vp_wpc=2102 ! climatological deep layer moisture
! * Group VV=VCLIV: vegetation diagnostic fields:
integer(kind=jpim) :: vv_arg=2201
integer(kind=jpim) :: vv_sab=2202
integer(kind=jpim) :: vv_d2=2203
integer(kind=jpim) :: vv_iveg=2204
integer(kind=jpim) :: vv_rsmin=2205
integer(kind=jpim) :: vv_lai=2206
integer(kind=jpim) :: vv_hv=2207 
integer(kind=jpim) :: vv_z0h=2208 
integer(kind=jpim) :: vv_als=2209
integer(kind=jpim) :: vv_alv=2210
! * Group VN=VCLIN: cloudiness diagnostic predictors:
integer :: vn_top=2301
integer :: vn_bas=2302
integer :: vn_acpr=2303
integer :: vn_accpr=2304
integer :: vn_accpr5=2305
! * Group VH=VCLIH: convective cloud diagnostic fields:
integer(kind=jpim) :: vh_tcch=2401
integer(kind=jpim) :: vh_scch=2402
integer(kind=jpim) :: vh_bcch=2403
integer(kind=jpim) :: vh_pblh=2404
integer(kind=jpim) :: vh_spsh=2405
integer(kind=jpim) :: vh_qsh =2406
! Group VA=VCLIA: aerosol diagnostic fields:
integer(kind=jpim) :: va_sea=2501
integer(kind=jpim) :: va_lan=2502
integer(kind=jpim) :: va_soo=2503
integer(kind=jpim) :: va_des=2504
integer(kind=jpim) :: va_sul=2505
integer(kind=jpim) :: va_vol=2506
! Group  VG=VCLIG: ice-coupler diagnostic fields
integer(kind=jpim) :: vg_icfr=2601
integer(kind=jpim) :: vg_soup=2602
integer(kind=jpim) :: vg_irup=2603
integer(kind=jpim) :: vg_chss=2604
integer(kind=jpim) :: vg_evap=2605
integer(kind=jpim) :: vg_taux=2606
integer(kind=jpim) :: vg_tauy=2607
!  Group VC=VO3ABC: A,B and C (Climatological ozone profiles) diagnostic fields
integer(kind=jpim) :: vc_a=2701
integer(kind=jpim) :: vc_b=2702
integer(kind=jpim) :: vc_c=2703
! Group V2=VDIAGO2: 2-D climatological/diagnostic fields for an ocean mixed layer model (KPP)
integer(kind=jpim) :: v2_ocdep=2801
integer(kind=jpim) :: v2_ustrc=2802
integer(kind=jpim) :: v2_vstrc=2803
! Group V3=VDIAGO3: 3-D climatological/diagnostic fields for an ocean mixed layer model (KPP):
integer(kind=jpim) :: v3_difm=2901
integer(kind=jpim) :: v3_dift=2902
integer(kind=jpim) :: v3_difs=2903
integer(kind=jpim) :: v3_advt=2904
integer(kind=jpim) :: v3_advs=2905
integer(kind=jpim) :: v3_tri0=2906
integer(kind=jpim) :: v3_tri1=2907
integer(kind=jpim) :: v3_swdk=2908
integer(kind=jpim) :: v3_zo=2909
integer(kind=jpim) :: v3_ho=2910
integer(kind=jpim) :: v3_do=2911
integer(kind=jpim) :: v3_ho_inv=2912
integer(kind=jpim) :: v3_uoc=2913
integer(kind=jpim) :: v3_voc=2914

! * Group VD=VDIAG: (ECMWF) diagnostic fields:
integer(kind=jpim) :: vd_lsp=3001
integer(kind=jpim) :: vd_cp=3002 
integer(kind=jpim) :: vd_sf=3003 
integer(kind=jpim) :: vd_fzra=3004 
integer(kind=jpim) :: vd_bld=3005 
integer(kind=jpim) :: vd_sshf=3006 
integer(kind=jpim) :: vd_slhf=3007 
integer(kind=jpim) :: vd_nee=3008 
integer(kind=jpim) :: vd_gpp=3009 
integer(kind=jpim) :: vd_rec=3010 
integer(kind=jpim) :: vd_msl=3011 
integer(kind=jpim) :: vd_sp=3012 
integer(kind=jpim) :: vd_tcc=3013 
integer(kind=jpim) :: vd_10u=3014 
integer(kind=jpim) :: vd_10v=3015 
integer(kind=jpim) :: vd_2t=3016 
integer(kind=jpim) :: vd_2d=3017 
integer(kind=jpim) :: vd_ssr=3018 
integer(kind=jpim) :: vd_str=3019 
integer(kind=jpim) :: vd_tsr=3020 
integer(kind=jpim) :: vd_ttr=3021
integer(kind=jpim) :: vd_ewss=3022 
integer(kind=jpim) :: vd_nsss=3023 
integer(kind=jpim) :: vd_e=3024 
integer(kind=jpim) :: vd_pev=3025 
integer(kind=jpim) :: vd_ccc=3026 
integer(kind=jpim) :: vd_lcc=3027 
integer(kind=jpim) :: vd_mcc=3028 
integer(kind=jpim) :: vd_hcc=3029 
integer(kind=jpim) :: vd_lgws=3030 
integer(kind=jpim) :: vd_mgws=3031 
integer(kind=jpim) :: vd_gwd=3032 
integer(kind=jpim) :: vd_mx2t=3033 
integer(kind=jpim) :: vd_mn2t=3034 
integer(kind=jpim) :: vd_mx2t6=3035 
integer(kind=jpim) :: vd_mn2t6=3036 
integer(kind=jpim) :: vd_ro=3037 
integer(kind=jpim) :: vd_sro=3038 
integer(kind=jpim) :: vd_ssro=3039 
integer(kind=jpim) :: vd_alb=3040 
integer(kind=jpim) :: vd_iewss=3041 
integer(kind=jpim) :: vd_insss=3042 
integer(kind=jpim) :: vd_isshf=3043 
integer(kind=jpim) :: vd_ie=3044 
integer(kind=jpim) :: vd_inee=3045 
integer(kind=jpim) :: vd_igpp=3046 
integer(kind=jpim) :: vd_irec=3047 
integer(kind=jpim) :: vd_csf=3048 
integer(kind=jpim) :: vd_lssf=3049 
integer(kind=jpim) :: vd_mxtpr=3050 
integer(kind=jpim) :: vd_mntpr=3051 
integer(kind=jpim) :: vd_mxtpr6=3052 
integer(kind=jpim) :: vd_mntpr6=3053 
integer(kind=jpim) :: vd_tpr=3054 
integer(kind=jpim) :: vd_lsrr=3055 
integer(kind=jpim) :: vd_crr=3056
integer(kind=jpim) :: vd_lssfr=3057 
integer(kind=jpim) :: vd_csfr=3058
integer(kind=jpim) :: vd_ptype=3059 
integer(kind=jpim) :: vd_ilspf=3060 
integer(kind=jpim) :: vd_z0f=3061 
integer(kind=jpim) :: vd_lz0h=3062 
integer(kind=jpim) :: vd_tcw=3063 
integer(kind=jpim) :: vd_tcwv=3064 
integer(kind=jpim) :: vd_tclw=3065 
integer(kind=jpim) :: vd_tciw=3066 
integer(kind=jpim) :: vd_tcrw=3067 
integer(kind=jpim) :: vd_tcsw=3068 
integer(kind=jpim) :: vd_tcslw=3069 
integer(kind=jpim) :: vd_ssrd=3070
integer(kind=jpim) :: vd_strd=3071 
integer(kind=jpim) :: vd_ssrdc=3072 
integer(kind=jpim) :: vd_strdc=3073 
integer(kind=jpim) :: vd_blh=3074 
integer(kind=jpim) :: vd_sund=3075 
integer(kind=jpim) :: vd_spar=3076 
integer(kind=jpim) :: vd_suvb=3077 
integer(kind=jpim) :: vd_sfdir=3078 
integer(kind=jpim) :: vd_scdir=3079 
integer(kind=jpim) :: vd_sdsrp=3080 
integer(kind=jpim) :: vd_cape=3081
integer(kind=jpim) :: vd_capes=3082
integer(kind=jpim) :: vd_tsrc=3083
integer(kind=jpim) :: vd_ttrc=3084 
integer(kind=jpim) :: vd_ssrc=3085 
integer(kind=jpim) :: vd_strc=3086 
integer(kind=jpim) :: vd_es=3087 
integer(kind=jpim) :: vd_smlt=3088 
integer(kind=jpim) :: vd_10fg=3089 
integer(kind=jpim) :: vd_10fg6=3090 
integer(kind=jpim) :: vd_10fgcv=3091 
integer(kind=jpim) :: vd_i10fg=3092
integer(kind=jpim) :: vd_lspf=3093
integer(kind=jpim) :: vd_tco3=3094 
integer(kind=jpim) :: vd_vimd=3095 
integer(kind=jpim) :: vd_sparc=3096 
integer(kind=jpim) :: vd_stinc=3097 
integer(kind=jpim) :: vd_cbase=3098 
integer(kind=jpim) :: vd_0degl=3099 
integer(kind=jpim) :: vd_visih=3100 
integer(kind=jpim) :: vd_cin=3101 
integer(kind=jpim) :: vd_kindex=3102 
integer(kind=jpim) :: vd_ttindex=3103 
integer(kind=jpim) :: vd_cbasea=3104 
integer(kind=jpim) :: vd_ctopc=3105 
integer(kind=jpim) :: vd_ztwetb0=3106 
integer(kind=jpim) :: vd_ztwetb1=3107 
integer(kind=jpim) :: vd_tcghg=3108
integer(kind=jpim) :: vd_tcchem=3109
integer(kind=jpim) :: vd_aerodiag=3110
integer(kind=jpim) :: vd_aero_wvl_diag=3111
integer(kind=jpim) :: vd_100u=3112 
integer(kind=jpim) :: vd_100v=3113 
integer(kind=jpim) :: vd_zust=3114 
integer(kind=jpim) :: vd_10nu=3115 
integer(kind=jpim) :: vd_10nv=3116 
integer(kind=jpim) :: vd_dndzn=3117 
integer(kind=jpim) :: vd_dndza=3118 
integer(kind=jpim) :: vd_dctb=3119
integer(kind=jpim) :: vd_tplb=3120 
integer(kind=jpim) :: vd_tplt=3121 
integer(kind=jpim) :: vd_odss=3122 
integer(kind=jpim) :: vd_oddu=3123 
integer(kind=jpim) :: vd_odom=3124 
integer(kind=jpim) :: vd_odbc=3125 
integer(kind=jpim) :: vd_odsu=3126
integer(kind=jpim) :: vd_odni=3127
integer(kind=jpim) :: vd_odam=3128 
integer(kind=jpim) :: vd_odvfa=3129 
integer(kind=jpim) :: vd_odvsu=3130 
integer(kind=jpim) :: vd_aepm1=3131 
integer(kind=jpim) :: vd_aepm25=3132 
integer(kind=jpim) :: vd_aepm10=3133 
integer(kind=jpim) :: vd_uvbed=3134
integer(kind=jpim) :: vd_uvbedcs=3135 
integer(kind=jpim) :: vd_litoti=3136
integer(kind=jpim) :: vd_litota=3137 
integer(kind=jpim) :: vd_licgi=3138
integer(kind=jpim) :: vd_licga=3139

! Group SM=SATSIM: (ECMWF) simulated satellite images
integer(kind=jpim) :: sm_clbt=3201
integer(kind=jpim) :: sm_csbt=3202

! Group WS=WAVES: surface prognostic quantities over sea (used by IFS)
integer(kind=jpim) :: ws_char=3301
integer(kind=jpim) :: ws_ustokes=3302
integer(kind=jpim) :: ws_vstokes=3303
integer(kind=jpim) :: ws_phioc=3304
integer(kind=jpim) :: ws_phiaw=3305
integer(kind=jpim) :: ws_tauoc=3306
integer(kind=jpim) :: ws_emean=3307
integer(kind=jpim) :: ws_fmean=3308

! * Group VX=VCLIX: auxilary climatological diagnostic fields:
integer(kind=jpim) :: vx_oro=3401
integer(kind=jpim) :: vx_tsc=3402
integer(kind=jpim) :: vx_pws=3403
integer(kind=jpim) :: vx_pwp=3404
integer(kind=jpim) :: vx_sno=3405
integer(kind=jpim) :: vx_tpc=3406
integer(kind=jpim) :: vx_sab=3407
integer(kind=jpim) :: vx_xd2=3408
integer(kind=jpim) :: vx_lsm=3409
integer(kind=jpim) :: vx_iveg=3410
integer(kind=jpim) :: vx_arg=3411
integer(kind=jpim) :: vx_rsmin=3412
integer(kind=jpim) :: vx_lai=3413
integer(kind=jpim) :: vx_veg=3414
! * Group VK=VCLIK: Convective cloud pseudo-historic fields:
integer(kind=jpim) :: vk_udgro=3501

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
integer(kind=jpim), parameter :: d2none = 0 ! no second dimension
integer(kind=jpim), parameter :: d2full = 1 ! full model levels
integer(kind=jpim), parameter :: d2half = 2 ! half model levels
integer(kind=jpim), parameter :: d2soil = 3 ! soil model levels
integer(kind=jpim), parameter :: nleveltypes_main = 3

! 3rd dimension info - AJGDB where does this come from when it's used for real?
integer(kind=jpim), parameter :: nlev_3d = 2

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
type(type_fvar), ALLOCATABLE, intent(inout) :: metadata(:)
integer(kind=jpim),       intent(  out) :: kleveltypes
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
integer(kind=jpim) :: jfid
character(len=jp_name_max_len) :: clname

IF (LHOOK) CALL DR_HOOK('FIELD_DEFINITIONS:MAIN_FIELD_SET_METADATA',0,ZHOOK_HANDLE)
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
call set_fvar(metadata,fid%vcasrs,'vcasrs',2,d2full,'???',1) ! ky: obsolete field (deep-layer models pruned)
call set_fvar(metadata,fid%rdlasr,'rdlasr',2,d2full,'???',1) ! ky: obsolete field (deep-layer models pruned)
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
!call set_fvar(metadata,fid%ghg, 'ghg',  2,d2full,'Greenhouse gases',3)         ! NFTBC
!call set_fvar(metadata,fid%grg, 'grg',  2,d2full,'Reactive gases',3)           ! NFTBC
!call set_fvar(metadata,fid%aero,'aero', 2,d2full,'Aerosols',3)                 ! NFTBC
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
call set_fvar(metadata,fid%vf_fp1 ,    'vf_fp1',1,d2none,' surface orography in the 2nd part of fullpos-927',20)
call set_fvar(metadata,fid%vf_bcbf ,   'vf_bcbf',1,d2none,' black carbon biogenic',20)
call set_fvar(metadata,fid%vf_bcff ,   'vf_bcff',1,d2none,' black carbon fossil fuel',20)
call set_fvar(metadata,fid%vf_bcgf ,   'vf_bcgf',1,d2none,' black carbon gfed',20)
call set_fvar(metadata,fid%vf_ombf ,   'vf_ombf',1,d2none,' organic matter biogenic',20)
call set_fvar(metadata,fid%vf_omff ,   'vf_omff',1,d2none,' organic matter fossil fuel',20)
call set_fvar(metadata,fid%vf_omgf ,   'vf_omgf',1,d2none,' organic matter gfed',20)
call set_fvar(metadata,fid%vf_injf ,   'vf_injf',1,d2none,' height of maximum injection for biomass burning emissions',20)
call set_fvar(metadata,fid%vf_so2l ,   'vf_so2l',1,d2none,' sulphate low-level',20)
call set_fvar(metadata,fid%vf_so2h ,   'vf_so2h',1,d2none,' sulphate higher-level',20)
call set_fvar(metadata,fid%vf_so2dd ,  'vf_so2dd',1,d2none,' sulphate dry dep velocity',20)
call set_fvar(metadata,fid%vf_sogf ,   'vf_sogf',1,d2none,' sulphate gfed',20)
call set_fvar(metadata,fid%vf_soa  ,   'vf_soa',1,d2none,' secondary organic',20)
call set_fvar(metadata,fid%vf_volc ,   'vf_volc',1,d2none,' volcanic continuous',20)
call set_fvar(metadata,fid%vf_vole ,   'vf_vole',1,d2none,' volcanic explosive',20)
call set_fvar(metadata,fid%vf_dmso ,   'vf_dmso',1,d2none,' oceanic DMS',20)
call set_fvar(metadata,fid%vf_soaco ,  'vf_dmso',1,d2none,' SOA from CO',20)
call set_fvar(metadata,fid%vf_volcalti,'vf_volcalti',1,d2none,' altitude of volcanoes',20)
call set_fvar(metadata,fid%vf_fca1,    'vf_fca1',1,d2none,' fraction of calcite over dust 1st bin',20)
call set_fvar(metadata,fid%vf_fca2,    'vf_fca2',1,d2none,' fraction of calcite over dust 2st bin',20)
call set_fvar(metadata,fid%vf_aerdep,  'vf_aerdep',1,d2none,' dust emission potential',20) 
call set_fvar(metadata,fid%vf_aerlts,  'vf_aerlts',1,d2none,' dust lifting threshold speed ',20)
call set_fvar(metadata,fid%vf_aerscc,  'vf_aerscc',1,d2none,' dust soil clay content',20)
call set_fvar(metadata,fid%vf_chemflx, 'vf_chemflx',1,d2none,' chemistry emissions',20)
call set_fvar(metadata,fid%vf_chemdv,  'vf_chemdv',1,d2none,' chemistry deposition velocity',20)
call set_fvar(metadata,fid%vf_nudm,    'vf_nudm ',1,d2none,' nudging mask',20)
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
call set_fvar(metadata,fid%vn_accpr5,'vn_accpr5',1,d2none,'accumulated total precipitation trajectory for assimilation (group VN=VCLIN)',23)
! Group VH
call set_fvar(metadata,fid%vh_tcch,'vh_tcch',1,d2none,'total convective cloudiness',24)
call set_fvar(metadata,fid%vh_scch,'vh_scch',1,d2none,'convective cloud summit',24)
call set_fvar(metadata,fid%vh_bcch,'vh_bcch',1,d2none,'convective cloud base',24)
call set_fvar(metadata,fid%vh_pblh,'vh_pblh',1,d2none,'PBL height',24)
call set_fvar(metadata,fid%vh_spsh,'vh_spsh',1,d2none,'variable for prognostic convection scheme (ALARO)',24)
call set_fvar(metadata,fid%vh_qsh,'vh_qsh',1,d2none,'surface moisture historic variable (used by TOUCANS)',24)
! Group VK
call set_fvar(metadata,fid%vk_udgro,'vk_udgro',1,d2none,'ud top position (accsu)',35)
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
call set_fvar(metadata,fid%vd_tpr,'vd_tpr',1,d2none,'',30)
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
call set_fvar(metadata,fid%vd_tcchem,'vd_tcchem',1,d2none,'',30)
call set_fvar(metadata,fid%vd_aerodiag,'vd_aerodiag',1,d2none,'',30)
call set_fvar(metadata,fid%vd_aero_wvl_diag,'vd_aero_vwl_diag',1,d2none,'',30)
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
call set_fvar(metadata,fid%vd_odss,'vd_odss',1,d2none,'',30)
call set_fvar(metadata,fid%vd_oddu,'vd_oddu',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odom,'vd_odom',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odbc,'vd_odbc',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odsu,'vd_odsu',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odni,'vd_odni',1,d2none,'',30)
call set_fvar(metadata,fid%vd_odam,'vd_odam',1,d2none,'',30)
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
call set_fvar(metadata,fid%vx_arg,'vx_arg',1,d2none,'silt percentage within soil',34)
call set_fvar(metadata,fid%vx_rsmin,'vx_rsmin',1,d2none,'climatologic stomatal minimum resistance',34)
call set_fvar(metadata,fid%vx_lai,'vx_lai',1,d2none,'leaf area index',34)
call set_fvar(metadata,fid%vx_veg,'vx_veg',1,d2none,'vegetation cover',34)


! Dynamically-assigned COMPO fields in GFL
do jfid=fid%compo_3d_first, fid%compo_3d_last
write (clname, fmt='("compo_3d_",I5.5)') jfid
call set_fvar(metadata,jfid,clname,2,d2full,'Atomospheric composition 3D field',3)
end do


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

IF (LHOOK) CALL DR_HOOK('FIELD_DEFINITIONS:MAIN_FIELD_SET_METADATA',1,ZHOOK_HANDLE)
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
real(kind=jprb), pointer :: z1d(:), z2d(:,:),z3d(:,:,:)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FIELD_DEFINITIONS:MAIN_FIELD_MAP_STORAGE',0,ZHOOK_HANDLE)
ll_nullify = .false.
if (present(ld_nullify)) ll_nullify = ld_nullify

if(ll_nullify) then
  z1d=>null()
  z2d=>null()
  z3d=>null()
else
  if(present(storage_1d)) z1d => storage_1d
  if(present(storage_2d)) z2d => storage_2d
  if(present(storage_3d)) z3d => storage_3d
endif

! Field name mapping (F7)
select case(kid)

! GMV
case(fid%u)
  this%u => z2d 
case(fid%v)
  this%v => z2d 
case(fid%div)
  this%div => z2d
case(fid%vor)
  this%vor => z2d
case(fid%t)
  this%t => z2d
case(fid%pd)
  this%pd => z2d 
case(fid%vd)
  this%vd => z2d 
case(fid%nhx)
  this%nhx => z2d
case(fid%edot)
  this%edot => z2d
case(fid%vcasrs)      ! ky: obsolete field 'vcasrs' (deep-layer models pruned)
  this%vcasrs => z2d
case(fid%rdlasr)      ! ky: obsolete field 'rdlasr' (deep-layer models pruned)
  this%rdlasr => z2d
case(fid%sgrtl)
  this%sgrtl => z2d
case(fid%sgrtm)
  this%sgrtm => z2d
case(fid%unl)
  this%unl => z2d
case(fid%unl_si)
  this%unl_si => z2d
case(fid%vnl)
  this%vnl => z2d
case(fid%vnl_si)
  this%vnl_si => z2d
case(fid%tnl)
  this%tnl => z2d
case(fid%tnl_si)
  this%tnl_si => z2d
case(fid%spnl)
  this%spnl => z2d
case(fid%spnl_si)
  this%spnl_si => z2d
case(fid%vwvnl)
  this%vwvnl => z2d
case(fid%vdnl_si)
  this%vdnl_si => z2d
case(fid%pdnl)
  this%pdnl => z2d
case(fid%pdnl_si)
  this%pdnl_si => z2d
case(fid%gw)
  this%gw => z2d
case(fid%curhs)
  this%curhs => z2d
case(fid%cvrhs)
  this%cvrhs => z2d
case(fid%ctrhs)
  this%ctrhs => z2d
case(fid%cspdrhs)
  this%cspdrhs => z2d
case(fid%csvdrhs)
  this%csvdrhs => z2d
case(fid%cunl)
  this%cunl => z2d
case(fid%cvnl)
  this%cvnl => z2d
case(fid%ctnl)
  this%ctnl => z2d
case(fid%cspnl)
  this%cspnl => z2d
case(fid%cvwvnl)
  this%cvwvnl => z2d
case(fid%cspdnl)
  this%cspdnl => z2d
case(fid%cupt)
  this%cupt => z2d
case(fid%cvpt)
  this%cvpt => z2d
case(fid%ctpt)
  this%ctpt=> z2d
case(fid%cpdpt)
  this%cpdpt => z2d
case(fid%cvdpt)
  this%cvdpt => z2d
case(fid%dphi)
  this%dphi => z2d
case(fid%nhxnl)
  this%nhxnl => z2d
case(fid%cnhxnl)
  this%cnhxnl => z2d

! GFL      
case(fid%q)
  this%q  => z2d 
case(fid%o3)
  this%o3 => z2d 
case(fid%l)
  this%l  => z2d
case(fid%i)
  this%i  => z2d
case(fid%a)
  this%a  => z2d
case(fid%s)
  this%s  => z2d
case(fid%r)
  this%r  => z2d
case(fid%g)
  this%g  => z2d
case(fid%h)
  this%h  => z2d
case(fid%lconv)
  this%lconv  => z2d
case(fid%iconv)
  this%iconv  => z2d
case(fid%rconv)
  this%rconv  => z2d
case(fid%sconv)
  this%sconv  => z2d
case(fid%tke)
  this%tke  => z2d
case(fid%tte)
  this%tte  => z2d
case(fid%efb1)
  this%efb1  => z2d
case(fid%efb2)
  this%efb2  => z2d
case(fid%efb3)
  this%efb3  => z2d
case(fid%mxl)
  this%mxl  => z2d
case(fid%src)
  this%src  => z2d
case(fid%shtur)
  this%shtur  => z2d
case(fid%fqtur)
  this%fqtur  => z2d
case(fid%fstur)
  this%fstur  => z2d
case(fid%cvv)
  this%cvv  => z2d
case(fid%rkth)
  this%rkth  => z2d
case(fid%rktqv)
  this%rktqv  => z2d
case(fid%rktqc)
  this%rktqc  => z2d
case(fid%cpf)
  this%cpf  => z2d
case(fid%spf)
  this%spf  => z2d
case(fid%cvgq)
  this%cvgq  => z2d
case(fid%uom)
  this%uom  => z2d
case(fid%ual)
  this%ual  => z2d
case(fid%dom)
  this%dom  => z2d
case(fid%dal)
  this%dal  => z2d
case(fid%uen)
  this%uen  => z2d
case(fid%unebh)
  this%unebh  => z2d
case(fid%lrad)
  this%lrad  => z2d
case(fid%irad)
  this%irad  => z2d
case(fid%rspec)
  this%rspec  => z2d
case(fid%extra3d)
  this%extra3d  => z3d
case(fid%ezdiag)
  this%ezdiag  => z3d

! Pressure
case(fid%pre)
  this%pre  => z2d
case(fid%pref)
  this%pref  => z2d
case(fid%delp)
  this%delp  => z2d

! GMVS
case(fid%sp)
  this%sp  => z1d
case(fid%csppt)
  this%csppt  => z1d
case(fid%dbbc)
  this%dbbc  => z1d
case(fid%gws)
  this%gws  => z1d
case(fid%csprhs)
  this%csprhs => z1d
case(fid%spnl2)
  this%spnl2 => z1d
case(fid%cspnl2)
  this%cspnl2 => z1d
case(fid%prehyds)
  this%prehyds  => z1d

! mean winds for lelem
case(fid%u_mean)
  this%u_mean => z1d
case(fid%v_mean)
  this%v_mean => z1d

! Constants
case(fid%orog)
  this%orog  => z1d
case(fid%cori)
  this%cori  => z1d
case(fid%gnordl)
  this%gnordl  => z1d
case(fid%gnordm)
  this%gnordm  => z1d

!Cloud
case(fid%ccc)
  this%ccc  => z1d
case(fid%lcc)
  this%lcc  => z1d
case(fid%mcc)
  this%mcc  => z1d
case(fid%hcc)
  this%hcc  => z1d
case(fid%tcc)
  this%tcc  => z1d

! Surface

! Group SB
case(fid%sb_t)
  this%sb_t  => z2d
case(fid%sb_q)
  this%sb_q  => z2d
case(fid%sb_tl)
  this%sb_tl  => z2d

! Group SG
case(fid%sg_f)
  this%sg_f  => z1d
case(fid%sg_a)
  this%sg_a  => z1d
case(fid%sg_r)
  this%sg_r  => z1d
case(fid%sg_t)
  this%sg_t  => z1d

! Group SL
case(fid%sl_lict)
  this%sl_lict  => z1d
case(fid%sl_lmlt)
  this%sl_lmlt  => z1d
case(fid%sl_ltlt)
  this%sl_ltlt  => z1d
case(fid%sl_lblt)
  this%sl_lblt  => z1d
case(fid%sl_lshf)
  this%sl_lshf  => z1d
case(fid%sl_licd)
  this%sl_licd  => z1d
case(fid%sl_lmld)
  this%sl_lmld  => z1d

! Group RR
case(fid%rr_t)
  this%rr_t  => z1d
case(fid%rr_w)
  this%rr_w  => z1d
case(fid%rr_fc)
  this%rr_fc => z1d
case(fid%rr_ic)
  this%rr_ic => z1d
case(fid%rr_fp1)
  this%rr_fp1 => z1d

! Group CL
case(fid%cl_tcls)
  this%cl_tcls  => z1d
case(fid%cl_hucls)
  this%cl_hucls  => z1d

! Group OM
case(fid%om_to)
  this%om_to  => z1d
case(fid%om_so)
  this%om_so  => z1d
case(fid%om_uo)
  this%om_uo  => z1d
case(fid%om_vo)
  this%om_vo  => z1d

! Group EP
case(fid%ep_ep)
  this%ep_ep  => z2d

! Group X2
case(fid%x2_x2)
  this%x2_x2  => z2d

! Group CI
case(fid%ci_ci)
  this%ci_ci  => z2d

! Group VF
case(fid%vf_z0f)
  this%vf_z0f  => z1d
case(fid%vf_albf)
  this%vf_albf  => z1d
case(fid%vf_emisf)
  this%vf_emisf  => z1d
case(fid%vf_getrl)
  this%vf_getrl  => z1d
case(fid%vf_lsm)
  this%vf_lsm  => z1d
case(fid%vf_veg)
  this%vf_veg  => z1d
case(fid%vf_vrlan)
  this%vf_vrlan  => z1d
case(fid%vf_vrldi)
  this%vf_vrldi  => z1d
case(fid%vf_sig)
  this%vf_sig  => z1d
case(fid%vf_albsf)
  this%vf_albsf  => z1d
case(fid%vf_lan)
  this%vf_lan  => z1d
case(fid%vf_sst)
  this%vf_sst  => z1d
case(fid%vf_sss)
  this%vf_sss => z1d
case(fid%vf_lz0h)
  this%vf_lz0h  => z1d
case(fid%vf_cvl)
  this%vf_cvl  => z1d
case(fid%vf_cvh)
  this%vf_cvh  => z1d
case(fid%vf_tvl)
  this%vf_tvl  => z1d
case(fid%vf_tvh)
  this%vf_tvh  => z1d
case(fid%vf_lail)
  this%vf_lail  => z1d
case(fid%vf_laih)
  this%vf_laih  => z1d
case(fid%vf_soty)
  this%vf_soty  => z1d
case(fid%vf_clk)
  this%vf_clk  => z1d
case(fid%vf_dl)
  this%vf_dl  => z1d
case(fid%vf_ci)
  this%vf_ci  => z1d
case(fid%vf_ucur)
  this%vf_ucur  => z1d
case(fid%vf_vcur)
  this%vf_vcur  => z1d
case(fid%vf_z0rlf)
  this%vf_z0rlf  => z1d
case(fid%vf_co2o)
  this%vf_co2o  => z1d
case(fid%vf_co2b)
  this%vf_co2b  => z1d
case(fid%vf_co2a)
  this%vf_co2a  => z1d
case(fid%vf_co2f)
  this%vf_co2f  => z1d
case(fid%vf_cgpp)
  this%vf_cgpp  => z1d
case(fid%vf_crec)
  this%vf_crec  => z1d
case(fid%vf_ch4ag)
  this%vf_ch4ag  => z1d
case(fid%vf_ch4f)
  this%vf_ch4f  => z1d
case(fid%vf_sdfor)
  this%vf_sdfor  => z1d
case(fid%vf_aluvp)
  this%vf_aluvp  => z1d
case(fid%vf_aluvd)
  this%vf_aluvd  => z1d
case(fid%vf_alnip)
  this%vf_alnip  => z1d
case(fid%vf_alnid)
  this%vf_alnid  => z1d
case(fid%vf_fp1)
  this%vf_fp1  => z1d
case(fid%vf_bcbf)
  this%vf_bcbf  => z1d
case(fid%vf_bcff)
  this%vf_bcff  => z1d
case(fid%vf_bcgf)
  this%vf_bcgf  => z1d
case(fid%vf_ombf)
  this%vf_ombf  => z1d
case(fid%vf_omff)
  this%vf_omff  => z1d
case(fid%vf_omgf)
  this%vf_omgf  => z1d
case(fid%vf_injf)
  this%vf_injf  => z1d
case(fid%vf_so2l)
  this%vf_so2l  => z1d
case(fid%vf_so2h)
  this%vf_so2h  => z1d
case(fid%vf_so2dd)
  this%vf_so2dd  => z1d
case(fid%vf_sogf)
  this%vf_sogf  => z1d
case(fid%vf_soa)
  this%vf_soa  => z1d
case(fid%vf_volc)
  this%vf_volc  => z1d
case(fid%vf_vole)
  this%vf_vole  => z1d
case(fid%vf_dmso)
  this%vf_dmso  => z1d
case(fid%vf_soaco)
  this%vf_soaco  => z1d
case(fid%vf_volcalti)
  this%vf_volcalti  => z1d
case(fid%vf_fca1)
  this%vf_fca1  => z1d
case(fid%vf_fca2)
  this%vf_fca2  => z1d
case(fid%vf_aerdep)
  this%vf_aerdep  => z1d
case(fid%vf_aerlts)
  this%vf_aerlts  => z1d
case(fid%vf_aerscc)
  this%vf_aerscc  => z1d
case(fid%vf_chemflx)
  this%vf_chemflx  => z1d
case(fid%vf_chemdv)
  this%vf_chemdv  => z1d
case(fid%vf_nudm)
  this%vf_nudm  => z1d

! Group VP
case(fid%vp_tpc)
  this%vp_tpc  => z1d
case(fid%vp_wpc)
  this%vp_wpc  => z1d


! Group VV
case(fid%vv_arg)
  this%vv_arg  => z1d
case(fid%vv_sab)
  this%vv_sab  => z1d
case(fid%vv_d2)
  this%vv_d2  => z1d
case(fid%vv_iveg)
  this%vv_iveg  => z1d
case(fid%vv_rsmin)
  this%vv_rsmin  => z1d
case(fid%vv_lai)
  this%vv_lai  => z1d
case(fid%vv_hv)
  this%vv_hv  => z1d
case(fid%vv_z0h)
  this%vv_z0h  => z1d
case(fid%vv_als)
  this%vv_als  => z1d
case(fid%vv_alv)
  this%vv_alv  => z1d

! Group VN
case(fid%vn_top)
  this%vn_top  => z1d
case(fid%vn_bas)
  this%vn_bas  => z1d
case(fid%vn_acpr)
  this%vn_acpr  => z1d
case(fid%vn_accpr)
  this%vn_accpr  => z1d
case(fid%vn_accpr5)
  this%vn_accpr5  => z1d
! Group VH
case(fid%vh_tcch)
  this%vh_tcch  => z1d
case(fid%vh_scch)
  this%vh_scch  => z1d
case(fid%vh_bcch)
  this%vh_bcch  => z1d
case(fid%vh_pblh)
  this%vh_pblh  => z1d
case(fid%vh_spsh)
  this%vh_spsh  => z1d
case(fid%vh_qsh)
  this%vh_qsh  => z1d
! Group VK
case(fid%vk_udgro)
  this%vk_udgro  => z1d
! Group VA
case(fid%va_sea)
  this%va_sea  => z1d
case(fid%va_lan)
  this%va_lan  => z1d
case(fid%va_soo)
  this%va_soo  => z1d
case(fid%va_des)
  this%va_des  => z1d
case(fid%va_sul)
  this%va_sul  => z1d
case(fid%va_vol)
  this%va_vol  => z1d

! Group VG
case(fid%vg_icfr)
  this%vg_icfr  => z1d
case(fid%vg_soup)
  this%vg_soup  => z1d
case(fid%vg_irup)
  this%vg_irup  => z1d
case(fid%vg_chss)
  this%vg_chss  => z1d
case(fid%vg_evap)
  this%vg_evap  => z1d
case(fid%vg_taux)
  this%vg_taux  => z1d
case(fid%vg_tauy)
  this%vg_tauy  => z1d

! Group VC
case(fid%vc_a)
  this%vc_a  => z1d
case(fid%vc_b)
  this%vc_b  => z1d
case(fid%vc_c)
  this%vc_c  => z1d

! Group V2
case(fid%v2_ocdep)
  this%v2_ocdep  => z1d
case(fid%v2_ustrc)
  this%v2_ustrc  => z1d
case(fid%v2_vstrc)
  this%v2_vstrc  => z1d

! Group V3
case(fid%v3_difm)
  this%v3_difm  => z2d
case(fid%v3_dift)
  this%v3_dift  => z2d
case(fid%v3_difs)
  this%v3_difs  => z2d
case(fid%v3_advt)
  this%v3_advt  => z2d
case(fid%v3_advs)
  this%v3_advs  => z2d
case(fid%v3_tri0)
  this%v3_tri0  => z2d
case(fid%v3_tri1)
  this%v3_tri1  => z2d
case(fid%v3_swdk)
  this%v3_swdk  => z2d
case(fid%v3_zo)
  this%v3_zo  => z2d
case(fid%v3_ho)
  this%v3_ho  => z2d
case(fid%v3_do)
  this%v3_do  => z2d
case(fid%v3_ho_inv)
  this%v3_ho_inv  => z2d
case(fid%v3_uoc)
  this%v3_uoc  => z2d
case(fid%v3_voc)
  this%v3_voc  => z2d

! Group WS
case(fid%ws_char)
  this%ws_char  => z1d
case(fid%ws_ustokes)
  this%ws_ustokes  => z1d
case(fid%ws_vstokes)
  this%ws_vstokes  => z1d
case(fid%ws_phioc)
  this%ws_phioc  => z1d
case(fid%ws_phiaw)
  this%ws_phiaw  => z1d
case(fid%ws_tauoc)
  this%ws_tauoc  => z1d
case(fid%ws_emean)
  this%ws_emean  => z1d
case(fid%ws_fmean)
  this%ws_fmean  => z1d

! Group VD
case(fid%vd_lsp)
  this%vd_lsp  => z1d
case(fid%vd_cp)
  this%vd_cp  => z1d
case(fid%vd_sf)
  this%vd_sf  => z1d
case(fid%vd_fzra)
  this%vd_fzra  => z1d
case(fid%vd_bld)
  this%vd_bld  => z1d
case(fid%vd_sshf)
  this%vd_sshf  => z1d
case(fid%vd_slhf)
  this%vd_slhf  => z1d
case(fid%vd_nee)
  this%vd_nee  => z1d
case(fid%vd_gpp)
  this%vd_gpp  => z1d
case(fid%vd_rec)
  this%vd_rec  => z1d
case(fid%vd_msl)
  this%vd_msl  => z1d
case(fid%vd_sp)
  this%vd_sp  => z1d
case(fid%vd_tcc)
  this%vd_tcc  => z1d
case(fid%vd_10u)
  this%vd_10u  => z1d
case(fid%vd_10v)
  this%vd_10v  => z1d
case(fid%vd_2t)
  this%vd_2t  => z1d
case(fid%vd_2d)
  this%vd_2d  => z1d
case(fid%vd_ssr)
  this%vd_ssr  => z1d
case(fid%vd_str)
  this%vd_str  => z1d
case(fid%vd_tsr)
  this%vd_tsr  => z1d
case(fid%vd_ttr)
  this%vd_ttr  => z1d
case(fid%vd_ewss)
  this%vd_ewss  => z1d
case(fid%vd_nsss)
  this%vd_nsss  => z1d
case(fid%vd_e)
  this%vd_e  => z1d
case(fid%vd_pev)
  this%vd_pev  => z1d
case(fid%vd_ccc)
  this%vd_ccc  => z1d
case(fid%vd_lcc)
  this%vd_lcc  => z1d
case(fid%vd_mcc)
  this%vd_mcc  => z1d
case(fid%vd_hcc)
  this%vd_hcc  => z1d
case(fid%vd_lgws)
  this%vd_lgws  => z1d
case(fid%vd_mgws)
  this%vd_mgws  => z1d
case(fid%vd_gwd)
  this%vd_gwd  => z1d
case(fid%vd_mx2t)
  this%vd_mx2t  => z1d
case(fid%vd_mn2t)
  this%vd_mn2t  => z1d
case(fid%vd_mx2t6)
  this%vd_mx2t6  => z1d
case(fid%vd_mn2t6)
  this%vd_mn2t6  => z1d
case(fid%vd_ro)
  this%vd_ro  => z1d
case(fid%vd_sro)
  this%vd_sro  => z1d
case(fid%vd_ssro)
  this%vd_ssro  => z1d
case(fid%vd_alb)
  this%vd_alb  => z1d
case(fid%vd_iewss)
  this%vd_iewss  => z1d
case(fid%vd_insss)
  this%vd_insss  => z1d
case(fid%vd_isshf)
  this%vd_isshf  => z1d
case(fid%vd_ie)
  this%vd_ie  => z1d
case(fid%vd_inee)
  this%vd_inee  => z1d
case(fid%vd_igpp)
  this%vd_igpp  => z1d
case(fid%vd_irec)
  this%vd_irec  => z1d
case(fid%vd_csf)
  this%vd_csf  => z1d
case(fid%vd_lssf)
  this%vd_lssf  => z1d
case(fid%vd_mxtpr)
  this%vd_mxtpr  => z1d
case(fid%vd_mntpr)
  this%vd_mntpr  => z1d
case(fid%vd_mxtpr6)
  this%vd_mxtpr6  => z1d
case(fid%vd_mntpr6)
  this%vd_mntpr6  => z1d
case(fid%vd_tpr)
  this%vd_tpr  => z1d
case(fid%vd_lsrr)
  this%vd_lsrr  => z1d
case(fid%vd_crr)
  this%vd_crr  => z1d
case(fid%vd_lssfr)
  this%vd_lssfr  => z1d
case(fid%vd_csfr)
  this%vd_csfr  => z1d
case(fid%vd_ptype)
  this%vd_ptype  => z1d
case(fid%vd_ilspf)
  this%vd_ilspf  => z1d
case(fid%vd_z0f)
  this%vd_z0f  => z1d
case(fid%vd_lz0h)
  this%vd_lz0h  => z1d
case(fid%vd_tcw)
  this%vd_tcw  => z1d
case(fid%vd_tcwv)
  this%vd_tcwv  => z1d
case(fid%vd_tclw)
  this%vd_tclw  => z1d
case(fid%vd_tciw)
  this%vd_tciw  => z1d
case(fid%vd_tcrw)
  this%vd_tcrw  => z1d
case(fid%vd_tcsw)
  this%vd_tcsw  => z1d
case(fid%vd_tcslw)
  this%vd_tcslw  => z1d
case(fid%vd_ssrd)
  this%vd_ssrd  => z1d
case(fid%vd_strd)
  this%vd_strd  => z1d
case(fid%vd_ssrdc)
  this%vd_ssrdc  => z1d
case(fid%vd_strdc)
  this%vd_strdc  => z1d
case(fid%vd_blh)
  this%vd_blh  => z1d
case(fid%vd_sund)
  this%vd_sund  => z1d
case(fid%vd_spar)
  this%vd_spar  => z1d
case(fid%vd_suvb)
  this%vd_suvb  => z1d
case(fid%vd_sfdir)
  this%vd_sfdir  => z1d
case(fid%vd_scdir)
  this%vd_scdir  => z1d
case(fid%vd_sdsrp)
  this%vd_sdsrp  => z1d
case(fid%vd_cape)
  this%vd_cape  => z1d
case(fid%vd_capes)
  this%vd_capes  => z1d
case(fid%vd_tsrc)
  this%vd_tsrc  => z1d
case(fid%vd_ttrc)
  this%vd_ttrc  => z1d
case(fid%vd_ssrc)
  this%vd_ssrc  => z1d
case(fid%vd_strc)
  this%vd_strc  => z1d
case(fid%vd_es)
  this%vd_es  => z1d
case(fid%vd_smlt)
  this%vd_smlt  => z1d
case(fid%vd_10fg)
  this%vd_10fg  => z1d
case(fid%vd_10fg6)
  this%vd_10fg6  => z1d
case(fid%vd_10fgcv)
  this%vd_10fgcv  => z1d
case(fid%vd_i10fg)
  this%vd_i10fg  => z1d
case(fid%vd_lspf)
  this%vd_lspf  => z1d
case(fid%vd_tco3)
  this%vd_tco3  => z1d
case(fid%vd_vimd)
  this%vd_vimd  => z1d
case(fid%vd_sparc)
  this%vd_sparc  => z1d
case(fid%vd_stinc)
  this%vd_stinc  => z1d
case(fid%vd_cbase)
  this%vd_cbase  => z1d
case(fid%vd_0degl)
  this%vd_0degl  => z1d
case(fid%vd_visih)
  this%vd_visih  => z1d
case(fid%vd_cin)
  this%vd_cin  => z1d
case(fid%vd_kindex)
  this%vd_kindex  => z1d
case(fid%vd_ttindex)
  this%vd_ttindex  => z1d
case(fid%vd_cbasea)
  this%vd_cbasea  => z1d
case(fid%vd_ctopc)
  this%vd_ctopc  => z1d
case(fid%vd_ztwetb0)
  this%vd_ztwetb0  => z1d
case(fid%vd_ztwetb1)
  this%vd_ztwetb1  => z1d
case(fid%vd_tcghg)
  this%vd_tcghg  => z1d
case(fid%vd_tcchem)
  this%vd_tcchem  => z1d
case(fid%vd_aerodiag)
  this%vd_aerodiag  => z2d
case(fid%vd_aero_wvl_diag)
  this%vd_aero_wvl_diag  => z2d
case(fid%vd_100u)
  this%vd_100u  => z1d
case(fid%vd_100v)
  this%vd_100v  => z1d
case(fid%vd_zust)
  this%vd_zust  => z1d
case(fid%vd_10nu)
  this%vd_10nu  => z1d
case(fid%vd_10nv)
  this%vd_10nv  => z1d
case(fid%vd_dndzn)
  this%vd_dndzn  => z1d
case(fid%vd_dndza)
  this%vd_dndza  => z1d
case(fid%vd_dctb)
  this%vd_dctb  => z1d
case(fid%vd_tplb)
  this%vd_tplb  => z1d
case(fid%vd_tplt)
  this%vd_tplt  => z1d
case(fid%vd_odss)
  this%vd_odss  => z1d
case(fid%vd_oddu)
  this%vd_oddu  => z1d
case(fid%vd_odom)
  this%vd_odom  => z1d
case(fid%vd_odbc)
  this%vd_odbc  => z1d
case(fid%vd_odsu)
  this%vd_odsu  => z1d
case(fid%vd_odni)
  this%vd_odni  => z1d
case(fid%vd_odam)
  this%vd_odam  => z1d
case(fid%vd_odvfa)
  this%vd_odvfa  => z1d
case(fid%vd_odvsu)
  this%vd_odvsu  => z1d
case(fid%vd_aepm1)
  this%vd_aepm1  => z1d
case(fid%vd_aepm25)
  this%vd_aepm25  => z1d
case(fid%vd_aepm10)
  this%vd_aepm10  => z1d
case(fid%vd_uvbed)
  this%vd_uvbed  => z1d
case(fid%vd_uvbedcs)
  this%vd_uvbedcs  => z1d
case(fid%vd_litoti)
  this%vd_litoti  => z1d
case(fid%vd_litota)
  this%vd_litota  => z1d
case(fid%vd_licgi)
  this%vd_licgi  => z1d
case(fid%vd_licga)
  this%vd_licga  => z1d

! Group SM
case(fid%sm_clbt)
  this%sm_clbt  => z2d
case(fid%sm_csbt)
  this%sm_csbt  => z2d

! Group VX
case(fid%vx_oro)
  this%vx_oro   => z1d
case(fid%vx_tsc)
  this%vx_tsc   => z1d
case(fid%vx_pws)
  this%vx_pws   => z1d
case(fid%vx_pwp)
  this%vx_pwp   => z1d
case(fid%vx_sno)
  this%vx_sno   => z1d
case(fid%vx_tpc)
  this%vx_tpc   => z1d
case(fid%vx_sab)
  this%vx_sab   => z1d
case(fid%vx_xd2)
  this%vx_xd2   => z1d
case(fid%vx_lsm)
  this%vx_lsm   => z1d
case(fid%vx_iveg)
  this%vx_iveg  => z1d
case(fid%vx_arg)
  this%vx_arg   => z1d
case(fid%vx_rsmin)
  this%vx_rsmin => z1d
case(fid%vx_lai)
  this%vx_lai   => z1d
case(fid%vx_veg)
  this%vx_veg   => z1d

! SLB2
case(fid%vvel)
  this%vvel   => z2d

case default

  call abor1('Missing variable in pointer mapping case statement')

end select
IF (LHOOK) CALL DR_HOOK('FIELD_DEFINITIONS:MAIN_FIELD_MAP_STORAGE',1,ZHOOK_HANDLE)

end subroutine main_field_map_storage

end module field_definitions

