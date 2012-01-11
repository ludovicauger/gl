#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE INITMDB(KNMXUPD, KNMXENKF)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE PARCMA
USE odbmp   , ONLY : ODBMP_myproc
USE OML_MOD , ONLY : OML_MAX_THREADS
IMPLICIT NONE
INTERFACE
#include "append_num.h"
#include "cmdb_reg.h"
#include "cmdb_vecreg.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: KNMXUPD, KNMXENKF
INTEGER(KIND=JPIM),save :: IMXUPD_saved = 0
INTEGER(KIND=JPIM),save :: IMXENKF_saved = 0
logical, save :: LL_called = .FALSE.
INTEGER(KIND=JPIM) :: rc, jup, jiter
character(len=64) :: CLvarname, CLmdbname
character(len=256) :: clinfo1, clinfo2
character(len=10) ::  env
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#include "yomdb_defs.h"
#include "inumtdef.h"
IF (LHOOK) CALL DR_HOOK('INITMDB',0,ZHOOK_HANDLE)
IF (IMXUPD_saved /= KNMXUPD) LL_called = .FALSE.
IF (IMXENKF_saved /= KNMXENKF) LL_called = .FALSE.
IF (LL_called .AND. LHOOK) CALL DR_HOOK('INITMDB',1,ZHOOK_HANDLE)
IF (LL_called) RETURN

do it = 1, inumt
!!  CALL cmdb_REG('@', 'MDB_AT_', MDB_AT_, it, rc)

!-----------------------------------------------
!-- New entries in ALPHABETICAL order, please !!
!-----------------------------------------------

! Aeolus_hdr, scalars
  CALL cmdb_REG('track@aeolus_hdr', 'MDB_track_AT_aeolus_hdr', MDB_TRACK_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('cellno@aeolus_hdr', 'MDB_cellno_AT_aeolus_hdr', MDB_CELLNO_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('prodflag@aeolus_hdr', 'MDB_prodflag_AT_aeolus_hdr', MDB_PRODFLAG_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('azimuth@aeolus_hdr', 'MDB_azimuth_AT_aeolus_hdr', MDB_AZIMUTH_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('aeolus_hdrflag@aeolus_hdr', 'MDB_aeo_hdrflag_AT_aeolus_hdr', MDB_AEO_HDRFLAG_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('azimuth@sat','MDB_azimuth_AT_sat',MDB_AZIMUTH_AT_SAT, it, rc)
  CALL cmdb_REG('geoid_seprtn@aeolus_hdr',  'MDB_geoid_seprtn_AT_aeolus_hdr',  MDB_GEOID_SEPRTN_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('mie_gwdhls@aeolus_hdr',    'MDB_mie_gwdhls_AT_aeolus_hdr',    MDB_MIE_GWDHLS_AT_AEOLUS_HDR,   it, rc)
  CALL cmdb_REG('mie_gwdhlswt@aeolus_hdr',  'MDB_mie_gwdhlswt_AT_aeolus_hdr',  MDB_MIE_GWDHLSWT_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('ray_gwdhls@aeolus_hdr',    'MDB_ray_gwdhls_AT_aeolus_hdr',    MDB_RAY_GWDHLS_AT_AEOLUS_HDR,   it, rc)
  CALL cmdb_REG('ray_gwdhlswt@aeolus_hdr',  'MDB_ray_gwdhlswt_AT_aeolus_hdr',  MDB_RAY_GWDHLSWT_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('laser_wavlen@aeolus_hdr',  'MDB_laser_wavlen_AT_aeolus_hdr',  MDB_LASER_WAVLEN_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('mie_calib_valid@aeolus_hdr','MDB_mie_cal_valid_AT_aeolus_hdr',MDB_MIE_CAL_VALID_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('mie_msmnsens@aeolus_hdr',  'MDB_mie_msmnsens_AT_aeolus_hdr',  MDB_MIE_MSMNSENS_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('mie_mszrfreq@aeolus_hdr',  'MDB_mie_mszrfreq_AT_aeolus_hdr',  MDB_MIE_MSZRFREQ_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('mie_msrspesd@aeolus_hdr',  'MDB_mie_msrspesd_AT_aeolus_hdr',  MDB_MIE_MSRSPESD_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('mie_rpmnsens@aeolus_hdr',  'MDB_mie_rpmnsens_AT_aeolus_hdr',  MDB_MIE_RPMNSENS_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('ray_calib_valid@aeolus_hdr', 'MDB_ray_cal_valid_AT_aeolus_hdr', &
   & MDB_RAY_CAL_VALID_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('ray_msmnsens@aeolus_hdr',  'MDB_ray_msmnsens_AT_aeolus_hdr',  MDB_RAY_MSMNSENS_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('ray_mszrfreq@aeolus_hdr',  'MDB_ray_mszrfreq_AT_aeolus_hdr',  MDB_RAY_MSZRFREQ_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('ray_msrspesd@aeolus_hdr',  'MDB_ray_msrspesd_AT_aeolus_hdr',  MDB_RAY_MSRSPESD_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('ray_rpmnsens@aeolus_hdr',  'MDB_ray_rpmnsens_AT_aeolus_hdr',  MDB_RAY_RPMNSENS_AT_AEOLUS_HDR, it, rc)
!
  CALL cmdb_REG('dem_int_lat@aeolus_hdr',   'MDB_dem_int_lat_AT_aeolus_hdr',   MDB_DEM_INT_LAT_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('dem_int_lon@aeolus_hdr',   'MDB_dem_int_lon_AT_aeolus_hdr',   MDB_DEM_INT_LON_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('dem_int_alt@aeolus_hdr',   'MDB_dem_int_alt_AT_aeolus_hdr',   MDB_DEM_INT_ALT_AT_AEOLUS_HDR, it, rc)
!
! Aeolus_hdr, vectors
  CALL cmdb_VECREG('productname@aeolus_hdr',  'MDB_productname_AT_aeolus_hdr', &
   & MDB_PRODUCTNAME_AT_AEOLUS_HDR,  1,  8, it, rc)
  CALL cmdb_VECREG('mie_errquant@aeolus_hdr', 'MDB_mie_errquant_AT_aeolus_hdr', &
   & MDB_MIE_ERRQUANT_AT_AEOLUS_HDR, 1,  3, it, rc)
  CALL cmdb_VECREG('ray_errquant@aeolus_hdr', 'MDB_ray_errquant_AT_aeolus_hdr', &
   & MDB_RAY_ERRQUANT_AT_AEOLUS_HDR, 1,  4, it, rc)
  CALL cmdb_VECREG('tripod_corrn@aeolus_hdr', 'MDB_tripod_corrn_AT_aeolus_hdr', &
   & MDB_TRIPOD_CORRN_AT_AEOLUS_HDR, 1, 16, it, rc)

! Aeolus_hdr, links
!
  CALL cmdb_VECREG('LINK(aeolus_hdr)@sat', 'MLNK_sat2aeolus_hdr', MLNK_SAT2AEOLUS_HDR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(aeolus_hdr_cal)@aeolus_hdr', 'MLNK_aeolus_hdr2aeolus_hdr_cal', &
           & MLNK_AEOLUS_HDR2AEOLUS_HDR_CAL, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(aeolus_1b)@aeolus_hdr', 'MLNK_aeolus_hdr2aeolus_1b', MLNK_AEOLUS_HDR2AEOLUS_1B, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(aeolus_auxmet)@aeolus_hdr', 'MLNK_aeolus_hdr2aeolus_auxmet', &
           & MLNK_AEOLUS_HDR2AEOLUS_AUXMET, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(aeolus_2b)@aeolus_hdr', 'MLNK_aeolus_hdr2aeolus_2b', MLNK_AEOLUS_HDR2AEOLUS_2B, 1, 2, it, rc)

! Aeolus_1b, scalars
  CALL cmdb_REG('azimuth@aeolus_1b', 'MDB_azimuth_AT_aeolus_1b', MDB_AZIMUTH_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('channel@aeolus_1b', 'MDB_channel_AT_aeolus_1b', MDB_CHANNEL_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('aeolus_bin1b@aeolus_1b', 'MDB_aeolus_bin1b_AT_aeolus_1b', MDB_AEOLUS_BIN1B_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('aeolus_meas@aeolus_1b', 'MDB_aeolus_meas_AT_aeolus_1b', MDB_AEOLUS_MEAS_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('lat@aeolus_1b', 'MDB_lat_AT_aeolus_1b', MDB_LAT_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('lon@aeolus_1b', 'MDB_lon_AT_aeolus_1b', MDB_LON_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('altitude@aeolus_1b', 'MDB_altitude_AT_aeolus_1b', MDB_ALTITUDE_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('doppler_shift@aeolus_1b', 'MDB_doppler_shift_AT_aeolus_1b', MDB_DOPPLER_SHIFT_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('aocs_los_veloc@aeolus_1b', 'MDB_aocs_los_veloc_AT_aeolus_1b', MDB_AOCS_LOS_VELOC_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('scat_ratio@aeolus_1b', 'MDB_scat_ratio_AT_aeolus_1b', MDB_SCAT_RATIO_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('raya_refpulse@aeolus_1b', 'MDB_raya_refpulse_AT_aeolus_1b', MDB_RAYA_REFPULSE_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('rayb_refpulse@aeolus_1b', 'MDB_rayb_refpulse_AT_aeolus_1b', MDB_RAYB_REFPULSE_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('mie_usefulsig@aeolus_1b', 'MDB_mie_usefulsig_AT_aeolus_1b', MDB_MIE_USEFULSIG_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('raya_usefulsig@aeolus_1b', 'MDB_raya_usefulsig_AT_aeolus_1b', MDB_RAYA_USEFULSIG_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('rayb_usefulsig@aeolus_1b', 'MDB_rayb_usefulsig_AT_aeolus_1b', MDB_RAYB_USEFULSIG_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('msbininvalid@aeolus_1b', 'MDB_msbininvalid_AT_aeolus_1b', MDB_MSBININVALID_AT_AEOLUS_1B, it, rc)
  CALL cmdb_REG('mie_snr@aeolus_1b',      'MDB_mie_snr_AT_aeolus_1b',      MDB_MIE_SNR_AT_AEOLUS_1B,      it, rc)
  CALL cmdb_REG('raya_snr@aeolus_1b',     'MDB_raya_snr_AT_aeolus_1b',     MDB_RAYA_SNR_AT_AEOLUS_1B,     it, rc)
  CALL cmdb_REG('rayb_snr@aeolus_1b',     'MDB_rayb_snr_AT_aeolus_1b',     MDB_RAYB_SNR_AT_AEOLUS_1B,     it, rc)

! Aeolus_1b, vectors
  CALL cmdb_VECREG('mie_ref_pulse@aeolus_1b', 'MDB_mie_ref_pulse_AT_aeolus_1b', &
   & MDB_MIE_REF_PULSE_AT_AEOLUS_1B, 1, 20, it, rc)
  CALL cmdb_VECREG('mie_meas_data@aeolus_1b', 'MDB_mie_meas_data_AT_aeolus_1b', &
   & MDB_MIE_MEAS_DATA_AT_AEOLUS_1B, 1, 20, it, rc)

! Aeolus_auxmet, all scalars
  CALL cmdb_REG('lat@aeolus_auxmet', 'MDB_lat_AT_aeolus_auxmet', MDB_LAT_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('lon@aeolus_auxmet', 'MDB_lon_AT_aeolus_auxmet', MDB_LON_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('lev@aeolus_auxmet', 'MDB_lev_AT_aeolus_auxmet', MDB_LEV_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('ptop@aeolus_auxmet', 'MDB_ptop_AT_aeolus_auxmet', MDB_PTOP_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('pnom@aeolus_auxmet', 'MDB_pnom_AT_aeolus_auxmet', MDB_PNOM_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('ztop@aeolus_auxmet', 'MDB_ztop_AT_aeolus_auxmet', MDB_ZTOP_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('znom@aeolus_auxmet', 'MDB_znom_AT_aeolus_auxmet', MDB_ZNOM_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('u@aeolus_auxmet', 'MDB_u_AT_aeolus_auxmet', MDB_U_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('v@aeolus_auxmet', 'MDB_v_AT_aeolus_auxmet', MDB_V_AT_AEOLUS_AUXMET, it, rc)
!
  CALL cmdb_REG('t@aeolus_auxmet', 'MDB_t_AT_aeolus_auxmet', MDB_T_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('rh@aeolus_auxmet', 'MDB_rh_AT_aeolus_auxmet', MDB_RH_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('q@aeolus_auxmet', 'MDB_q_AT_aeolus_auxmet', MDB_Q_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('cc@aeolus_auxmet', 'MDB_cc_AT_aeolus_auxmet', MDB_CC_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('clwc@aeolus_auxmet', 'MDB_clwc_AT_aeolus_auxmet', MDB_CLWC_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('ciwc@aeolus_auxmet', 'MDB_ciwc_AT_aeolus_auxmet', MDB_CIWC_AT_AEOLUS_AUXMET, it, rc)
!
  CALL cmdb_REG('error_t@aeolus_auxmet', 'MDB_error_t_AT_aeolus_auxmet', MDB_ERROR_T_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('error_rh@aeolus_auxmet', 'MDB_error_rh_AT_aeolus_auxmet', MDB_ERROR_RH_AT_AEOLUS_AUXMET, it, rc)
  CALL cmdb_REG('error_p@aeolus_auxmet', 'MDB_error_p_AT_aeolus_auxmet', MDB_ERROR_P_AT_AEOLUS_AUXMET, it, rc)

! Aeolus_2b, scalars
  CALL cmdb_REG('azimuth@aeolus_2b', 'MDB_azimuth_AT_aeolus_2b', MDB_AZIMUTH_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('channel@aeolus_2b', 'MDB_channel_AT_aeolus_2b', MDB_CHANNEL_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('bin2b@aeolus_2b', 'MDB_bin2b_AT_aeolus_2b', MDB_BIN2B_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('hlos_method@aeolus_2b', 'MDB_hlos_method_AT_aeolus_2b', MDB_HLOS_METHOD_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('cog_lat@aeolus_2b', 'MDB_cog_lat_AT_aeolus_2b', MDB_COG_LAT_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('cog_lon@aeolus_2b', 'MDB_cog_lon_AT_aeolus_2b', MDB_COG_LON_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('cog_zbase@aeolus_2b', 'MDB_cog_zbase_AT_aeolus_2b', MDB_COG_ZBASE_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('cog_ztop@aeolus_2b', 'MDB_cog_ztop_AT_aeolus_2b', MDB_COG_ZTOP_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('hlos@aeolus_2b', 'MDB_hlos_AT_aeolus_2b', MDB_HLOS_AT_AEOLUS_2B, it, rc)
  CALL cmdb_REG('hlos_err@aeolus_2b', 'MDB_hlos_err_AT_aeolus_2b', MDB_HLOS_ERR_AT_AEOLUS_2B, it, rc)
! Aeolus end

  CALL cmdb_REG('abnob@index', 'MDB_abnob_AT_index', MDB_ABNOB_AT_INDEX, it, rc)
  CALL cmdb_REG('acl@desc', 'MDB_acl_AT_desc', MDB_ACL_AT_DESC, it, rc)
  CALL cmdb_REG('albedo@modsurf', 'MDB_ALBEDO', MDB_ALBEDO, it, rc)
  CALL cmdb_REG('an_depar@body', 'MDBOMN', MDBOMN, it, rc)
  CALL cmdb_REG('anaprop@radar_body', 'MDB_anaprop_AT_radar_body', MDB_ANAPROP_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('andate@desc', 'MDB_andate_AT_desc', MDB_ANDATE_AT_DESC, it, rc)
  CALL cmdb_REG('anemoht@hdr', 'MDBHOAND', MDBHOAND, it, rc)
  CALL cmdb_REG('anemoht@hdr', 'MDBHOANP', MDBHOANP, it, rc)
  CALL cmdb_REG('anemoht@hdr', 'MDBHOANS', MDBHOANS, it, rc)
  CALL cmdb_REG('anemoht@hdr', 'MDBHOANT', MDBHOANT, it, rc)
  CALL cmdb_REG('datum_anflag@body', 'MDBFLG', MDBFLG, it, rc)
  CALL cmdb_REG('an_sens_obs@body', 'MDBASO', MDBASO, it, rc)
  CALL cmdb_REG('antenht@radar_station', 'MDB_antenht_AT_radar_station', MDB_ANTENHT_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('antime@desc', 'MDB_antime_AT_desc', MDB_ANTIME_AT_DESC, it, rc)
  !-- Note: If database CCMA/ECMA/ECMASCR, then aux1 is now found under aux_1 [23/1/04 SS]
  CALL cmdb_REG('aux1@body', 'MDB_aux1_AT_body', MDB_AUX1_AT_BODY, it, rc)

  CALL cmdb_REG('avhrr_num_clusters@iasi', 'MDB_avhrr_num_clusters_AT_iasi',&
       MDB_AVHRR_NUM_CLUSTERS_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_max_cluster@iasi', 'MDB_avhrr_max_cluster_AT_iasi',&
       MDB_AVHRR_MAX_CLUSTER_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_mean_ir@iasi', 'MDB_avhrr_mean_ir_AT_iasi',&
       MDB_AVHRR_MEAN_IR_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_mean_vis@iasi', 'MDB_avhrr_mean_vis_AT_iasi',&
       MDB_AVHRR_MEAN_VIS_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_stddev_ir@iasi', 'MDB_avhrr_stddev_ir_AT_iasi',&
       MDB_AVHRR_STDDEV_IR_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_stddev_vis@iasi', 'MDB_avhrr_stddev_vis_AT_iasi',&
       MDB_AVHRR_STDDEV_VIS_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_coldest_cluster_ir@iasi', &
       'MDB_avhrr_cold_cluster_AT_iasi',&
       MDB_AVHRR_COLD_CLUSTER_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_warmest_cluster_ir@iasi', &
       'MDB_avhrr_warm_cluster_AT_iasi',&
       MDB_AVHRR_WARM_CLUSTER_AT_IASI, it, rc)
  CALL cmdb_REG('avhrr_largest_cluster_ir@iasi', &
       'MDB_avhrr_larg_cluster_AT_iasi',&
       MDB_AVHRR_LARG_CLUSTER_AT_IASI, it, rc)

  CALL cmdb_REG('azimuth@scatt_body', 'MDBSCBAA', MDBSCBAA, it, rc)
  CALL cmdb_REG('azimuth@radar_body', 'MDB_azimuth_AT_radar_body', MDB_AZIMUTH_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('bandwidth@ssmi_body', 'MDBSSCBW', MDBSSCBW, it, rc)
  CALL cmdb_REG('baroht@hdr', 'MDBHOBAD', MDBHOBAD, it, rc)
  CALL cmdb_REG('baroht@hdr', 'MDBHOBAP', MDBHOBAP, it, rc)
  CALL cmdb_REG('baroht@hdr', 'MDBHOBAS', MDBHOBAS, it, rc)
  CALL cmdb_REG('baroht@hdr', 'MDBHOBAT', MDBHOBAT, it, rc)
  CALL cmdb_REG('beamwidth@radar_station', 'MDB_beamwidth_AT_radar_station', MDB_BEAMWIDTH_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('biascorr@body', 'MDBSSRB', MDBSSRB, it, rc)
  CALL cmdb_REG('biascorr@body', 'MDBTORB', MDBTORB, it, rc)
  CALL cmdb_REG('biascorr@body', 'MDBTORBA', MDBTORBA, it, rc)
  CALL cmdb_REG('varbc_ix@body', 'MDB_varbc_ix_AT_body', MDB_VARBC_IX_AT_BODY, it, rc)
  CALL cmdb_REG('biasctrl@body', 'MDB_biasctrl_AT_body', MDB_BIASCTRL_AT_BODY, it, rc)
  CALL cmdb_REG('datum_blacklist@body', 'MDBDBLE', MDBDBLE, it, rc)
  CALL cmdb_REG('report_blacklist@hdr', 'MDBRBLE', MDBRBLE, it, rc)
  CALL cmdb_REG('body_count@poolmask', 'MDB_body_count_AT_poolmask', MDB_BODY_COUNT_AT_POOLMASK, it, rc)
  CALL cmdb_REG('bufrtype@hdr', 'MDB_bufrtype_AT_hdr', MDB_BUFRTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('bufrtype@poolmask', 'MDB_bufrtype_AT_poolmask', MDB_BUFRTYPE_AT_POOLMASK, it, rc)
  CALL cmdb_REG('groupid@hdr', 'MDB_groupid_AT_hdr', MDB_GROUPID_AT_HDR, it, rc)
  CALL cmdb_REG('reportype@hdr', 'MDB_reportype_AT_hdr', MDB_REPORTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('cellno@scatt', 'MDBSCCNO', MDBSCCNO, it, rc)
  CALL cmdb_REG('chan_freq@satob', 'MDB_chan_freq_AT_satob', MDB_CHAN_FREQ_AT_SATOB, it, rc)
  CALL cmdb_REG('checksum@hdr', 'MDB_checksum_AT_hdr', MDB_CHECKSUM_AT_HDR, it, rc)
  CALL cmdb_REG('ciw@atovs', 'MDB_ciw_AT_atovs', MDB_CIW_AT_ATOVS, it, rc)
  CALL cmdb_REG('cld_fg_depar@body', 'MDB_cld_fg_depar_AT_body', MDB_CLD_FG_DEPAR_AT_BODY, it, rc)
  CALL cmdb_REG('cldcover@atovs', 'MDB_cldcover_AT_atovs', MDB_CLDCOVER_AT_ATOVS, it, rc)
  CALL cmdb_REG('cldne_1@atovs', 'MDB_cldne1_AT_atovs', MDB_CLDNE1_AT_ATOVS, it, rc)
  CALL cmdb_REG('cldne_2@atovs', 'MDB_cldne2_AT_atovs', MDB_CLDNE2_AT_ATOVS, it, rc)
  CALL cmdb_REG('cldne_3@atovs', 'MDB_cldne3_AT_atovs', MDB_CLDNE3_AT_ATOVS, it, rc)
  CALL cmdb_REG('cldptop_1@atovs', 'MDB_cldptop1_AT_atovs', MDB_CLDPTOP1_AT_ATOVS, it, rc)
  CALL cmdb_REG('cldptop_2@atovs', 'MDB_cldptop2_AT_atovs', MDB_CLDPTOP2_AT_ATOVS, it, rc)
  CALL cmdb_REG('cldptop_3@atovs', 'MDB_cldptop3_AT_atovs', MDB_CLDPTOP3_AT_ATOVS, it, rc)
  CALL cmdb_REG('cloud_cover@reo3', 'MDBRO3CLC', MDBRO3CLC, it, rc)
  CALL cmdb_REG('cloud_top_press@reo3', 'MDBRO3CP', MDBRO3CP, it, rc)
  CALL cmdb_REG('clw@atovs', 'MDB_clw_AT_atovs', MDB_CLW_AT_ATOVS, it, rc)

  CALL cmdb_REG('co2bg_s@co2_sink', 'MDB_co2bg_s_AT_co2_sink', MDB_CO2BG_S_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('co2er_s@co2_sink', 'MDB_co2er_s_AT_co2_sink', MDB_CO2ER_S_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('co2aner_s@co2_sink', 'MDB_co2aner_s_AT_co2_sink', MDB_CO2ANER_S_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('co2inc_s@co2_sink', 'MDB_co2inc_s_AT_co2_sink', MDB_CO2INC_S_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('co2bg_t@co2_sink', 'MDB_co2bg_t_AT_co2_sink', MDB_CO2BG_T_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('co2er_t@co2_sink', 'MDB_co2er_t_AT_co2_sink', MDB_CO2ER_T_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('co2aner_t@co2_sink', 'MDB_co2aner_t_AT_co2_sink', MDB_CO2ANER_T_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('co2inc_t@co2_sink', 'MDB_co2inc_t_AT_co2_sink', MDB_CO2INC_T_AT_CO2_SINK, it, rc)

  CALL cmdb_REG('codetype@poolmask', 'MDB_codetype_AT_poolmask', MDB_CODETYPE_AT_POOLMASK, it, rc)
  CALL cmdb_REG('comp_method@satob', 'MDBSBCMM', MDBSBCMM, it, rc)
  CALL cmdb_REG('cost@ssmi','MDB1D_cost',MDB1D_COST,it,rc)
  CALL cmdb_REG('creaby@desc', 'MDB_creaby_AT_desc', MDB_CREABY_AT_DESC, it, rc)
  CALL cmdb_REG('creadate@desc', 'MDB_creadate_AT_desc', MDB_CREADATE_AT_DESC, it, rc)
  CALL cmdb_REG('creatime@desc', 'MDB_creatime_AT_desc', MDB_CREATIME_AT_DESC, it, rc)
  CALL cmdb_REG('csr_pclear@body', 'MDB_csr_pclear_AT_body', MDB_CSR_PCLEAR_AT_BODY, it, rc)
  CALL cmdb_REG('csr_pcloudy@body', 'MDB_csr_pcloudy_AT_body', MDB_CSR_PCLOUDY_AT_BODY, it, rc)
  CALL cmdb_REG('ctopbg@cloud_sink', 'MDB_ctopbg_AT_cloud_sink', MDB_CTOPBG_AT_CLOUD_SINK, it, rc)
  CALL cmdb_REG('ctoper@cloud_sink', 'MDB_ctoper_AT_cloud_sink', MDB_CTOPER_AT_CLOUD_SINK, it, rc)
  CALL cmdb_REG('ctopinc@cloud_sink', 'MDB_ctopinc_AT_cloud_sink', MDB_CTOPINC_AT_CLOUD_SINK, it, rc)
  CALL cmdb_REG('camtbg@cloud_sink', 'MDB_camtbg_AT_cloud_sink', MDB_CAMTBG_AT_CLOUD_SINK, it, rc)
  CALL cmdb_REG('camter@cloud_sink', 'MDB_camter_AT_cloud_sink', MDB_CAMTER_AT_CLOUD_SINK, it, rc)
  CALL cmdb_REG('camtinc@cloud_sink', 'MDB_camtinc_AT_cloud_sink', MDB_CAMTINC_AT_CLOUD_SINK, it, rc)
  CALL cmdb_REG('dataproc@satob', 'MDBSBDPT', MDBSBDPT, it, rc)
  CALL cmdb_REG('date@hdr', 'MDBDAT', MDBDAT, it, rc)
  CALL cmdb_REG('dirskill@scatt_body', 'MDBSCDIS', MDBSCDIS, it, rc)
  CALL cmdb_REG('distance@radar_body', 'MDB_distance_AT_radar_body', MDB_DISTANCE_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('distribid@hdr', 'MDB_distribid_AT_hdr', MDB_DISTRIBID_AT_HDR, it, rc)
  CALL cmdb_REG('distribtype@hdr', 'MDB_distribtype_AT_hdr', MDB_DISTRIBTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('elevation@radar_body', 'MDB_elevation_AT_radar_body', MDB_ELEVATION_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('enda_count@body', 'MDB_enda_count_AT_body', MDB_ENDA_COUNT_AT_BODY, it, rc)
  CALL cmdb_REG('enda_count@hdr', 'MDB_enda_count_AT_hdr', MDB_ENDA_COUNT_AT_HDR, it, rc)
  CALL cmdb_REG('enda_member@desc', 'MDB_enda_member_AT_desc', MDB_ENDA_MEMBER_AT_DESC, it, rc)
  CALL cmdb_REG('enddate@timeslot_index', 'MDB_enddate_AT_timeslot_index', MDB_ENDDATE_AT_TIMESLOT_INDEX, it, rc)
  CALL cmdb_REG('endtime@timeslot_index', 'MDB_endtime_AT_timeslot_index', MDB_ENDTIME_AT_TIMESLOT_INDEX, it, rc)
  CALL cmdb_REG('entryno@body', 'MDBESQN', MDBESQN, it, rc)
  CALL cmdb_REG('epsg_1dvar@ssmi', 'MDB1DEPS', MDB1DEPS, it, rc)
  CALL cmdb_REG('datum_event1@body', 'MDBDEV1', MDBDEV1, it, rc)
  CALL cmdb_REG('report_event1@hdr', 'MDBREV1', MDBREV1, it, rc)
  CALL cmdb_REG('datum_event2@body', 'MDBDEV2', MDBDEV2, it, rc)
  CALL cmdb_REG('report_event2@hdr', 'MDBREV2', MDBREV2, it, rc)
  CALL cmdb_REG('expver@desc', 'MDB_expver_AT_desc', MDB_EXPVER_AT_DESC, it, rc)
  CALL cmdb_REG('class@desc', 'MDB_class_AT_desc', MDB_CLASS_AT_DESC, it, rc)
  CALL cmdb_REG('stream@desc', 'MDB_stream_AT_desc', MDB_STREAM_AT_DESC, it, rc)
  CALL cmdb_REG('type@desc', 'MDB_type_AT_desc', MDB_TYPE_AT_DESC, it, rc)
  CALL cmdb_REG('fc_sens_obs@body', 'MDBFSO', MDBFSO, it, rc)
  CALL cmdb_REG('failure_1dvar@ssmi', 'MDB1DFIN', MDB1DFIN, it, rc)
  CALL cmdb_REG('minim_status_1dvar@ssmi', 'MDB1DFIM', MDB1DFIM, it, rc)
  CALL cmdb_REG('failure_1dv@radar', 'MDB_failure_1dv_AT_radar', MDB_FAILURE_1DV_AT_RADAR, it, rc)
  CALL cmdb_REG('qc_a@body', 'MDB_qc_a', MDB_QC_A, it, rc)
  CALL cmdb_REG('qc_l@body', 'MDB_qc_l', MDB_QC_L, it, rc)
  CALL cmdb_REG('qc_pge@body', 'MDB_qc_pge', MDB_QC_PGE, it, rc)
  CALL cmdb_REG('fg_depar@body', 'MDBOMF', MDBOMF, it, rc)
  CALL cmdb_REG('fg_error@errstat', 'MDBFGE', MDBFGE, it, rc)
! ALLSKY entries

  CALL cmdb_REG('fg_rain_rate@allsky', 'MDB_fg_rain_rate', MDB_FG_RAIN_RATE, it, rc)
  CALL cmdb_REG('fg_snow_rate@allsky', 'MDB_fg_snow_rate', MDB_FG_SNOW_RATE, it, rc)
  CALL cmdb_REG('fg_tcwv@allsky', 'MDB_fg_tcwv', MDB_FG_TCWV, it, rc)
  CALL cmdb_REG('fg_cwp@allsky', 'MDB_fg_cwp', MDB_FG_CWP, it, rc)
  CALL cmdb_REG('fg_iwp@allsky', 'MDB_fg_iwp', MDB_FG_IWP, it, rc)
  CALL cmdb_REG('fg_rwp@allsky', 'MDB_fg_rwp', MDB_FG_RWP, it, rc)
  CALL cmdb_REG('fg_swp@allsky', 'MDB_fg_swp', MDB_FG_SWP, it, rc)
  CALL cmdb_REG('fg_rttov_cld_fraction@allsky', 'MDB_fg_rttov_cld_frac', MDB_FG_RTTOV_CLD_FRAC, it, rc)

! ALLSKY entries
  CALL cmdb_REG('an_rain_rate@allsky', 'MDB_an_rain_rate', MDB_AN_RAIN_RATE, it, rc)
  CALL cmdb_REG('an_snow_rate@allsky', 'MDB_an_snow_rate', MDB_AN_SNOW_RATE, it, rc)
  CALL cmdb_REG('an_tcwv@allsky', 'MDB_an_tcwv', MDB_AN_TCWV, it, rc)
  CALL cmdb_REG('an_cwp@allsky', 'MDB_an_cwp', MDB_AN_CWP, it, rc)
  CALL cmdb_REG('an_iwp@allsky', 'MDB_an_iwp', MDB_AN_IWP, it, rc)
  CALL cmdb_REG('an_rwp@allsky', 'MDB_an_rwp', MDB_AN_RWP, it, rc)
  CALL cmdb_REG('an_swp@allsky', 'MDB_an_swp', MDB_AN_SWP, it, rc)
  CALL cmdb_REG('an_rttov_cld_fraction@allsky', 'MDB_an_rttov_cld_frac', MDB_AN_RTTOV_CLD_FRAC, it, rc)

  CALL cmdb_REG('final_obs_error@errstat', 'MDBFOE', MDBFOE, it, rc)
  CALL cmdb_REG('flag@hdr', 'MDB_flag_AT_hdr', MDB_FLAG_AT_HDR, it, rc)
  CALL cmdb_REG('flgdyn@radar_body', 'MDB_flgdyn_AT_radar_body', MDB_FLGDYN_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('scanpos@reo3', 'MDBRO3FOV', MDBRO3FOV, it, rc)
  CALL cmdb_REG('frequency@ssmi_body', 'MDBSSCCF', MDBSSCCF, it, rc)
  CALL cmdb_REG('frequency@radar_station', 'MDB_frequency_AT_radar_station', MDB_FREQUENCY_AT_RADAR_STATION, it, rc)
! ALLSKY entries
  CALL cmdb_REG('gnorm_10mwind@allsky','MDB_gnorm_10mwind', MDB_GNORM_10MWIND, it, rc)
  CALL cmdb_REG('gnorm_skintemp@allsky','MDB_gnorm_skintemp', MDB_GNORM_SKINTEMP, it, rc)
  CALL cmdb_REG('gnorm_temp@allsky','MDB_gnorm_temp', MDB_GNORM_TEMP, it, rc)
  CALL cmdb_REG('gnorm_q@allsky','MDB_gnorm_q', MDB_GNORM_Q, it, rc)
  CALL cmdb_REG('gnorm_rainflux@allsky','MDB_gnorm_rainflux', MDB_GNORM_RAINFLUX, it, rc)
  CALL cmdb_REG('gnorm_snowflux@allsky','MDB_gnorm_snowflux', MDB_GNORM_SNOWFLUX, it, rc)
  CALL cmdb_REG('gnorm_clw@allsky','MDB_gnorm_clw', MDB_GNORM_CLW, it, rc)
  CALL cmdb_REG('gnorm_ciw@allsky','MDB_gnorm_ciw', MDB_GNORM_CIW, it, rc)
  CALL cmdb_REG('gnorm_cc@allsky','MDB_gnorm_cc', MDB_GNORM_CC, it, rc)

  CALL cmdb_REG('ob_p19@allsky','MDB_op_p19', MDB_OB_P19, it, rc)
  CALL cmdb_REG('fg_p19@allsky','MDB_fg_p19', MDB_FG_P19, it, rc)
  CALL cmdb_REG('an_p19@allsky','MDB_an_p19', MDB_AN_P19, it, rc)

  CALL cmdb_REG('ob_p37@allsky','MDB_op_p37', MDB_OB_P37, it, rc)
  CALL cmdb_REG('fg_p37@allsky','MDB_fg_p37', MDB_FG_P37, it, rc)
  CALL cmdb_REG('an_p37@allsky','MDB_an_p37', MDB_AN_P37, it, rc)

  CALL cmdb_REG('report_tbcloud@allsky','MDB_tbcloud',MDB_REPORT_TBCLOUD, it, rc)
  CALL cmdb_REG('gp_dist@hdr','MDB_GP_DIST', MDB_GP_DIST, it, rc)
  CALL cmdb_REG('gp_number@hdr','MDB_GP_NUMBER', MDB_GP_NUMBER, it, rc)
  CALL cmdb_REG('hdr_count@poolmask', 'MDB_hdr_count_AT_poolmask', MDB_HDR_COUNT_AT_POOLMASK, it, rc)
!*AF removed this column  CALL cmdb_REG('ident@hdr', 'MDB_ident_AT_hdr', MDB_IDENT_AT_HDR, it, rc)
  CALL cmdb_REG('ident@radar_station', 'MDB_ident_AT_radar_station', MDB_IDENT_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('incidence@scatt_body', 'MDBSCBIA', MDBSCBIA, it, rc)
  CALL cmdb_REG('incidence_angle@smos','MDB_TB_ANG_SMOS',MDB_TB_ANG_SMOS,it,rc)
  CALL cmdb_REG('inidate@desc', 'MDB_inidate_AT_desc', MDB_INIDATE_AT_DESC, it, rc)
  CALL cmdb_REG('initime@desc', 'MDB_initime_AT_desc', MDB_INITIME_AT_DESC, it, rc)
  CALL cmdb_REG('instdata@satob', 'MDBSBIUP', MDBSBIUP, it, rc)
  CALL cmdb_REG('instrument_type@reo3', 'MDBRO3IT', MDBRO3IT, it, rc)
  CALL cmdb_REG('invresid@scatt_body', 'MDBSCRES', MDBSCRES, it, rc)
  CALL cmdb_REG('iterno_conv_1dvar@ssmi', 'MDB1DNIT', MDB1DNIT, it, rc)
  CALL cmdb_REG('iternoconv_1dv@radar', 'MDB_iternoconv_1dv_AT_radar', MDB_ITERNOCONV_1DV_AT_RADAR, it, rc)
  CALL cmdb_REG('kp@scatt_body', 'MDBSCKP', MDBSCKP, it, rc)
  CALL cmdb_REG('kp_qf@scatt_body', 'MDBSCKPQ', MDBSCKPQ, it, rc)
  CALL cmdb_REG('kset@index', 'MDB_kset_AT_index', MDB_KSET_AT_INDEX, it, rc)
  CALL cmdb_REG('land_fraction@scatt_body', 'MDBSCLFR', MDBSCLFR, it, rc)
  CALL cmdb_REG('lat@hdr', 'MDBLAT', MDBLAT, it, rc)
  CALL cmdb_REG('lat@radar_station', 'MDB_lat_AT_radar_station', MDB_LAT_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('latlon_rad@desc', 'MDB_latlon_rad_AT_desc', MDB_LATLON_RAD_AT_DESC, it, rc)
  CALL cmdb_REG('lat_fovcorner_1@reo3', 'MDBRO3LA1', MDBRO3LA1, it, rc)
  CALL cmdb_REG('lat_fovcorner_2@reo3', 'MDBRO3LA2', MDBRO3LA2, it, rc)
  CALL cmdb_REG('lat_fovcorner_3@reo3', 'MDBRO3LA3', MDBRO3LA3, it, rc)
  CALL cmdb_REG('lat_fovcorner_4@reo3', 'MDBRO3LA4', MDBRO3LA4, it, rc)
  CALL cmdb_REG('level@body', 'MDBPILID', MDBPILID, it, rc)
  CALL cmdb_REG('level@body', 'MDBTELID', MDBTELID, it, rc)
  CALL cmdb_REG('likelihood@scatt_body', 'MDB_LIKELIHOOD_AT_SCATT_BODY', MDB_LIKELIHOOD_AT_SCATT_BODY, it, rc)
  CALL cmdb_REG('limb_azimuth@hdr', 'MDB_LIMB_AZIMUTH', MDB_LIMB_AZIMUTH, it, rc) ! sbh 19/05/2003
  CALL cmdb_REG('lon@hdr', 'MDBLON', MDBLON, it, rc)
  CALL cmdb_REG('lon@radar_station', 'MDB_lon_AT_radar_station', MDB_LON_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('lon_fovcorner_1@reo3', 'MDBRO3LO1', MDBRO3LO1, it, rc)
  CALL cmdb_REG('lon_fovcorner_2@reo3', 'MDBRO3LO2', MDBRO3LO2, it, rc)
  CALL cmdb_REG('lon_fovcorner_3@reo3', 'MDBRO3LO3', MDBRO3LO3, it, rc)
  CALL cmdb_REG('lon_fovcorner_4@reo3', 'MDBRO3LO4', MDBRO3LO4, it, rc)
  CALL cmdb_REG('lsm@modsurf', 'MDB_LSM', MDB_LSM, it, rc)
  CALL cmdb_REG('mapomm@index', 'MDB_mapomm_AT_index', MDB_MAPOMM_AT_INDEX, it, rc)
  CALL cmdb_REG('max_bodylen@poolmask', 'MDB_max_bodylen_AT_poolmask', MDB_MAX_BODYLEN_AT_POOLMASK, it, rc)
  CALL cmdb_REG('methane_correction@reo3', 'MDB_CH4COR_AT_REO3', MDB_CH4COR_AT_REO3, it, rc)
  CALL cmdb_REG('mf_log_p@body', 'MDBRBPIO', MDBRBPIO, it, rc)
  CALL cmdb_REG('mf_stddev@body', 'MDBRBOE', MDBRBOE, it, rc)
  CALL cmdb_REG('mf_vertco_type@body', 'MDBRBVC', MDBRBVC, it, rc)
  CALL cmdb_REG('modby@desc', 'MDB_modby_AT_desc', MDB_MODBY_AT_DESC, it, rc)
  CALL cmdb_REG('moddate@desc', 'MDB_moddate_AT_desc', MDB_MODDATE_AT_DESC, it, rc)
  CALL cmdb_REG('modtime@desc', 'MDB_modtime_AT_desc', MDB_MODTIME_AT_DESC, it, rc)
  CALL cmdb_REG('mpc@scatt_body', 'MDB_mpc_AT_scatt_body', MDB_MPC_AT_SCATT_BODY, it, rc)
  CALL cmdb_REG('msec@hdr', 'MDB_msec_AT_hdr', MDB_MSEC_AT_HDR, it, rc)
  CALL cmdb_REG('msg@bufr', 'MDB_msg_AT_bufr', MDB_MSG_AT_BUFR, it, rc)

  CALL cmdb_REG('mwemis_atlas_1@atovs_body','MDB_mwemis_atlas1',MDB_MWEMIS_ATLAS1,it,rc)
  CALL cmdb_REG('mwemis_atlas_2@atovs_body','MDB_mwemis_atlas2',MDB_MWEMIS_ATLAS2,it,rc)
  CALL cmdb_REG('mwemis_atlas_3@atovs_body','MDB_mwemis_atlas3',MDB_MWEMIS_ATLAS3,it,rc)
  CALL cmdb_REG('mwemis_atlas_4@atovs_body','MDB_mwemis_atlas4',MDB_MWEMIS_ATLAS4,it,rc)
  CALL cmdb_REG('mwskin_1@atovs_body','MDB_mwskin1',MDB_MWSKIN1,it,rc)
  CALL cmdb_REG('mwskin_2@atovs_body','MDB_mwskin2',MDB_MWSKIN2,it,rc)
  CALL cmdb_REG('mwatmo_trans@atovs_body','MDB_mwatmo_trans',MDB_MWATMO_TRANS,it,rc)

  CALL cmdb_REG('mwemis_atlas_1@surfemiss_body','MDB_mwemis_atlas1',MDB_MWEMIS_ATLAS1,it,rc)
  CALL cmdb_REG('mwemis_atlas_2@surfemiss_body','MDB_mwemis_atlas2',MDB_MWEMIS_ATLAS2,it,rc)
  CALL cmdb_REG('mwemis_atlas_3@surfemiss_body','MDB_mwemis_atlas3',MDB_MWEMIS_ATLAS3,it,rc)
  CALL cmdb_REG('mwemis_atlas_4@surfemiss_body','MDB_mwemis_atlas4',MDB_MWEMIS_ATLAS4,it,rc)
  CALL cmdb_REG('mwemis_sat_1@surfemiss_body','MDB_mwemis_sat1',MDB_MWEMIS_SAT1,it,rc)
  CALL cmdb_REG('mwemis_sat_2@surfemiss_body','MDB_mwemis_sat2',MDB_MWEMIS_SAT2,it,rc)
  CALL cmdb_REG('mwskin_1@surfemiss_body','MDB_mwskin1',MDB_MWSKIN1,it,rc)
  CALL cmdb_REG('mwskin_2@surfemiss_body','MDB_mwskin2',MDB_MWSKIN2,it,rc)
  CALL cmdb_REG('mwatmo_trans@surfemiss_body','MDB_mwatmo_trans',MDB_MWATMO_TRANS,it,rc)

  CALL cmdb_REG('mxup_traj@desc','MDB_mxup_traj_AT_desc', MDB_MXUP_TRAJ_AT_DESC, it, rc)
  CALL cmdb_REG('numtsl@desc','MDB_numtsl_AT_desc', MDB_NUMTSL_AT_DESC, it, rc)
  CALL cmdb_REG('nak@reo3_body', 'MDB_nak_AT_reo3_body', MDB_NAK_AT_REO3_BODY, it, rc)
  CALL cmdb_REG('nlayer@body', 'MDB_nlayer_AT_body', MDB_NLAYER_AT_BODY, it, rc)
  CALL cmdb_REG('nretr_amb@scatt', 'MDB_nretr_amb', MDB_NRETR_AMB, it, rc)
  CALL cmdb_REG('ntan@limb', 'MDB_ntan_AT_limb', MDB_NTAN_AT_LIMB, it, rc)
  CALL cmdb_REG('number_layers@reo3', 'MDBRO3NL', MDBRO3NL, it, rc)
  CALL cmdb_REG('numlev@hdr', 'MDB_numlev_AT_hdr', MDB_NUMLEV_AT_HDR, it, rc)
  CALL cmdb_REG('numactiveb@hdr', 'MDB_numactiveb_AT_hdr', MDB_NUMACTIVEB_AT_HDR, it, rc)
  CALL cmdb_REG('obs_ak_error@errstat', 'MDBOERAK', MDBOERAK, it, rc)
  CALL cmdb_REG('obs_corr_mask@errstat', 'MDB_obscormask_AT_errstat', MDB_OBSCORMASK_AT_ERRSTAT, it, rc)
  CALL cmdb_REG('obs_error@errstat', 'MDBOER', MDBOER, it, rc)
  CALL cmdb_REG('orography@modsurf', 'MDB_OROGRAPHY', MDB_OROGRAPHY, it, rc)
  CALL cmdb_REG('codetype@hdr', 'MDB_codetype_AT_hdr', MDB_CODETYPE_AT_HDR, it, rc)
  CALL cmdb_REG('instrument_type@hdr', 'MDB_insttype_AT_hdr', MDB_INSTTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('retrtype@hdr', 'MDB_retrtype_AT_hdr', MDB_RETRTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('areatype@hdr', 'MDB_areatype_AT_hdr', MDB_AREATYPE_AT_HDR, it, rc)
  CALL cmdb_REG('obstype@hdr', 'MDBOTP', MDBOTP, it, rc)
  CALL cmdb_REG('obstype@poolmask', 'MDB_obstype_AT_poolmask', MDB_OBSTYPE_AT_POOLMASK, it, rc)
  CALL cmdb_REG('obsvalue@body', 'MDBVAR', MDBVAR, it, rc)
! For GNSSRO tables (will be moved in gnssro tables)
  CALL cmdb_REG('obs_dndz@body', 'MDB_OBS_DNDZ_AT_ROBODY', MDB_OBS_DNDZ_AT_ROBODY, it, rc)
  CALL cmdb_REG('obs_refractivity@body', 'MDB_OBS_REFRACTIVITY_AT_ROBODY', MDB_OBS_REFRACTIVITY_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_dndz@body', 'MDB_BG_DNDZ_AT_ROBODY', MDB_BG_DNDZ_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_refractivity@body', 'MDB_BG_REFRACTIVITY_AT_ROBODY', MDB_BG_REFRACTIVITY_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_layerno@body', 'MDB_BG_LAYERNO_AT_ROBODY', MDB_BG_LAYERNO_AT_ROBODY, it, rc)
  CALL cmdb_REG('obs_tvalue@body', 'MDB_OBS_TVALUE_AT_ROBODY', MDB_OBS_TVALUE_AT_ROBODY, it, rc)
  CALL cmdb_REG('obs_zvalue@body', 'MDB_OBS_ZVALUE_AT_ROBODY', MDB_OBS_ZVALUE_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_tvalue@body', 'MDB_BG_TVALUE_AT_ROBODY', MDB_BG_TVALUE_AT_ROBODY, it, rc)

  CALL cmdb_REG('tbvalue@allsky_body', 'MDB_tbvalue', MDB_TBVALUE, it, rc)
  CALL cmdb_REG('tbvaluetl@allsky_body', 'MDB_tbvaluetl', MDB_TBVALUETL, it, rc)
  CALL cmdb_REG('tbvaluead@allsky_body', 'MDB_tbvaluead', MDB_TBVALUEAD, it, rc)
  CALL cmdb_REG('datum_tbflag@allsky_body', 'MDB_DATUM_TBFLAG', MDB_DATUM_TBFLAG, it, rc)
  CALL cmdb_REG('orbit@radiance', 'MDB_ORBIT_AT_RADIANCE', MDB_ORBIT_AT_RADIANCE, it, rc)
  CALL cmdb_REG('pers_error@errstat', 'MDBPER', MDBPER, it, rc)
  CALL cmdb_REG('polarisation@ssmi_body', 'MDBSSANP', MDBSSANP, it, rc)
  CALL cmdb_REG('polarisation@radar_body', 'MDB_polarisation_AT_radar_body', MDB_POLARISATION_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('polarisation@smos', 'MDB_polarisation_AT_smos', MDB_POLARISATION_AT_SMOS, it, rc)
  CALL cmdb_REG('poolno@poolmask', 'MDB_poolno_AT_poolmask', MDB_POOLNO_AT_POOLMASK, it, rc)
  CALL cmdb_REG('ppcode@body', 'MDBSYPC', MDBSYPC, it, rc)
  CALL cmdb_REG('prcp_prob@scatt_body', 'MDB_prcp_prob_AT_scatt_body', MDB_PRCP_PROB_AT_SCATT_BODY, it, rc)
  CALL cmdb_REG('predictor_10@atovs_pred', 'MDB1BCP10A', MDB1BCP10A, it, rc)
  CALL cmdb_REG('predictor_11@atovs_pred', 'MDB1BCP11A', MDB1BCP11A, it, rc)
  CALL cmdb_REG('predictor_12@atovs_pred', 'MDB1BCP12A', MDB1BCP12A, it, rc)
  CALL cmdb_REG('predictor_13@atovs_pred', 'MDB1BCP13A', MDB1BCP13A, it, rc)
  CALL cmdb_REG('predictor_14@atovs_pred', 'MDB1BCP14A', MDB1BCP14A, it, rc)
  CALL cmdb_REG('predictor_15@atovs_pred', 'MDB1BCP15A', MDB1BCP15A, it, rc)
  CALL cmdb_REG('predictor_16@atovs_pred', 'MDB1BCP16A', MDB1BCP16A, it, rc)

  CALL cmdb_REG('predictor_3@atovs_pred', 'MDB1BCP3A', MDB1BCP3A, it, rc)
  CALL cmdb_REG('predictor_5@atovs_pred', 'MDB1BCP5A', MDB1BCP5A, it, rc)
  CALL cmdb_REG('predictor_9@atovs_pred', 'MDB1BCP9A', MDB1BCP9A, it, rc)
  CALL cmdb_REG('vertco_reference_1@body', 'MDBPPP', MDBPPP, it, rc)
  CALL cmdb_REG('press@radar_body', 'MDB_press_AT_radar_body', MDB_PRESS_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('press@ssmi_body', 'MDB1DVPS', MDB1DVPS, it, rc)
  CALL cmdb_REG('vertco_reference_2@body', 'MDBPRL', MDBPRL, it, rc)
  CALL cmdb_REG('procid@index', 'MDB_procid_AT_index', MDB_PROCID_AT_INDEX, it, rc)
  CALL cmdb_REG('prodflag@scatt', 'MDBSCPFL', MDBSCPFL, it, rc)
  CALL cmdb_REG('product_type@reo3', 'MDBRO3PT', MDBRO3PT, it, rc)
  CALL cmdb_REG('provider_qc@iasi', 'MDB_provider_qc_AT_iasi',MDB_PROVIDER_QC_AT_IASI, it, rc)
  CALL cmdb_REG('q_1@ssmi_body', 'MDB1DVBQ', MDB1DVBQ, it, rc)
  CALL cmdb_REG('q_2@ssmi_body', 'MDB1DVAQ', MDB1DVAQ, it, rc)
  CALL cmdb_REG('q_1@radar_body', 'MDB_q1_AT_radar_body', MDB_Q1_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('q_2@radar_body', 'MDB_q2_AT_radar_body', MDB_Q2_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('q_1dv@radar_body', 'MDB_q_1dv_AT_radar_body', MDB_Q_1DV_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('qi_1@satob', 'MDBSBQI1', MDBSBQI1, it, rc)
  CALL cmdb_REG('qi_2@satob', 'MDBSBQI2', MDBSBQI2, it, rc)
  CALL cmdb_REG('qi_3@satob', 'MDBSBQI3', MDBSBQI3, it, rc)
  CALL cmdb_REG('snow_depth@modsurf', 'MDB_SNOW_DEPTH', MDB_SNOW_DEPTH, it, rc)
  CALL cmdb_REG('tb@satob', 'MDB_TB_AT_SATOB', MDB_TB_AT_SATOB, it, rc)
  CALL cmdb_REG('t@satob', 'MDB_T_AT_SATOB', MDB_T_AT_SATOB, it, rc)
  CALL cmdb_REG('height_assignment_method@satob','MDB_HEIGHT_ASSIGNMENT_METHOD_AT_SATOB', &
              & MDB_HEIGHT_ASSIGNMENT_METHOD_AT_SATOB,it,rc)
  CALL cmdb_REG('tracer_correlation_method@satob','MDB_TRACER_CORRELATION_METHOD_AT_SATOB', &
              & MDB_TRACER_CORRELATION_METHOD_AT_SATOB,it,rc)
  CALL cmdb_REG('land_sea@satob','MDB_LAND_SEA_AT_SATOB',MDB_LAND_SEA_AT_SATOB,it,rc)
  CALL cmdb_REG('shear@satob', 'MDB_SHEAR_AT_SATOB', MDB_SHEAR_AT_SATOB, it,rc)
  CALL cmdb_REG('t2m@modsurf', 'MDB_T2M', MDB_T2M, it, rc)
  CALL cmdb_REG('tsfc@modsurf', 'MDB_TSFC', MDB_TSFC, it, rc)
  CALL cmdb_REG('t200@satob', 'MDB_T200_AT_SATOB', MDB_T200_AT_SATOB, it, rc)
  CALL cmdb_REG('t500@satob', 'MDB_T500_AT_SATOB', MDB_T500_AT_SATOB, it, rc)
  CALL cmdb_REG('top_mean_t@satob','MDB_TOP_MEAN_T_AT_SATOB',MDB_TOP_MEAN_T_AT_SATOB,it,rc)
  CALL cmdb_REG('top_wv@satob','MDB_TOP_WV_AT_SATOB',MDB_TOP_WV_AT_SATOB,it,rc)
  CALL cmdb_REG('dt_by_dp@satob','MDB_DT_BY_DP_AT_SATOB',MDB_DT_BY_DP_AT_SATOB,it,rc)
  CALL cmdb_REG('p_best@satob','MDB_P_BEST_AT_SATOB',MDB_P_BEST_AT_SATOB,it,rc)
  CALL cmdb_REG('u_best@satob','MDB_U_BEST_AT_SATOB',MDB_U_BEST_AT_SATOB,it,rc)
  CALL cmdb_REG('v_best@satob','MDB_V_BEST_AT_SATOB',MDB_V_BEST_AT_SATOB,it,rc)
  CALL cmdb_REG('dd_best@satob','MDB_DD_BEST_AT_SATOB',MDB_DD_BEST_AT_SATOB,it,rc)
  CALL cmdb_REG('ff_best@satob','MDB_FF_BEST_AT_SATOB',MDB_FF_BEST_AT_SATOB,it,rc)
  CALL cmdb_REG('p_old@satob','MDB_P_OLD_AT_SATOB',MDB_P_OLD_AT_SATOB,it,rc)
  CALL cmdb_REG('u_old@satob','MDB_U_OLD_AT_SATOB',MDB_U_OLD_AT_SATOB,it,rc)
  CALL cmdb_REG('v_old@satob','MDB_V_OLD_AT_SATOB',MDB_V_OLD_AT_SATOB,it,rc)
  CALL cmdb_REG('quality_retrieval@reo3', 'MDBRO3QR', MDBRO3QR, it, rc)
  CALL cmdb_REG('rank_cld@body', 'MDB_rank_cld_AT_body', MDB_RANK_CLD_AT_BODY, it, rc)
  CALL cmdb_REG('radcost@ssmi_body', 'MDBS1DVC', MDBS1DVC, it, rc)
  CALL cmdb_REG('radcurv@hdr', 'MDBRADCURV', MDBRADCURV, it, rc)
  CALL cmdb_REG('reflcost@radar_body', 'MDB_reflcost_AT_radar_body', MDB_REFLCOST_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('rad_4dan@ssmi_body','MDB_rad_4dan_AT_ssmi_body',MDB_RAD_4DAN_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_an_depar@ssmi_body','MDB_rad_an_depar_AT_ssmi_body',MDB_RAD_AN_DEPAR_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_bias@ssmi_body','MDB_rad_bias_AT_ssmi_body',MDB_RAD_BIAS_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_fg_3d@ssmi_body','MDB_rad_fg_3d_AT_ssmi_body',MDB_RAD_FG_3D_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_fg_depar@ssmi_body','MDB_rad_fg_depar_AT_ssmi_body',MDB_RAD_FG_DEPAR_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_obs@ssmi_body','MDB_rad_obs_AT_ssmi_body',MDB_RAD_OBS_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_obs_err@ssmi_body','MDB_rad_obs_err_AT_ssmi_body',MDB_RAD_OBS_ERR_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('datum_rdbflag@body', 'MDBRDFL', MDBRDFL, it, rc)
  CALL cmdb_REG('report_rdbflag@hdr', 'MDBRFL', MDBRFL, it, rc)
  CALL cmdb_REG('rdbtype@hdr', 'MDB_rdbtype_AT_hdr', MDB_RDBTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('report_tbflag@smos','MDB_TB_FLAG_SMOS',MDB_TB_FLAG_SMOS,it,rc)
  CALL cmdb_REG('repres_error@errstat', 'MDBRER', MDBRER, it, rc)
  CALL cmdb_REG('retrsource@reo3', 'MDB_retrsource_AT_reo3', MDB_RETRSOURCE_AT_REO3, it, rc)
  CALL cmdb_REG('satem_dataproc@hdr', 'MDB_satem_dataproc_AT_hdr', MDB_SATEM_DATAPROC_AT_HDR, it, rc)
  CALL cmdb_REG('satem_instdata@hdr', 'MDB_satem_instdata_AT_hdr', MDB_SATEM_INSTDATA_AT_HDR, it, rc)
  CALL cmdb_REG('satellite_instrument@hdr', 'MDB_satinst_AT_hdr', MDB_SATINST_AT_HDR, it, rc)
  CALL cmdb_REG('satellite_instrument@poolmask', 'MDB_satinst_AT_poolmask', MDB_SATINST_AT_POOLMASK, it, rc)
  CALL cmdb_REG('satellite_instrument@sat', 'MDB_SATINST_AT_sat', MDB_SATINST_AT_SAT, it, rc)
  CALL cmdb_REG('satellite_identifier@sat', 'MDB_satid_AT_sat', MDB_SATID_AT_SAT, it, rc)
  CALL cmdb_REG('gen_centre@sat', 'MDB_gen_centre_AT_sat', MDB_GEN_CENTRE_AT_SAT, it, rc)
  CALL cmdb_REG('gen_subcentre@sat', 'MDB_gen_subcentre_AT_sat', MDB_GEN_SUBCENTRE_AT_SAT, it, rc)
  CALL cmdb_REG('datastream@sat', 'MDB_datastream_AT_sat', MDB_DATASTREAM_AT_SAT, it, rc)
  CALL cmdb_REG('scanline@radiance', 'MDB_SCANLINE_AT_RADIANCE', MDB_SCANLINE_AT_RADIANCE, it, rc)
  CALL cmdb_REG('scanpos@radiance', 'MDB_SCANPOS_AT_RADIANCE', MDB_SCANPOS_AT_RADIANCE, it, rc)
  CALL cmdb_REG('segment_size_x@satob', 'MDB_segment_size_x_AT_satob', MDB_SEGMENT_SIZE_X_AT_SATOB, it, rc)
  CALL cmdb_REG('segment_size_y@satob', 'MDB_segment_size_y_AT_satob', MDB_SEGMENT_SIZE_Y_AT_SATOB, it, rc)
  CALL cmdb_REG('sel_wnd_indx@scatt_body', 'MDB_sel_wnd_indx_AT_scatt_body', MDB_SEL_WND_INDX_AT_SCATT_BODY, it, rc)
  CALL cmdb_REG('sensor@hdr', 'MDBSSIA', MDBSSIA, it, rc)
  CALL cmdb_REG('sensor@poolmask', 'MDB_sensor_AT_poolmask', MDB_SENSOR_AT_POOLMASK, it, rc)
  CALL cmdb_REG('seqno@hdr', 'MDBONM', MDBONM, it, rc)
  CALL cmdb_REG('sfc_rain_3d_fg@ssmi','MDB1D_SFC_RAIN_3D_FG',MDB1D_SFC_RAIN_3D_FG,it,rc)
  CALL cmdb_REG('sfc_snow_3d_fg@ssmi','MDB1D_SFC_SNOW_3D_FG',MDB1D_SFC_SNOW_3D_FG,it,rc)
  CALL cmdb_REG('sfc_rain_3d_an@ssmi','MDB1D_SFC_RAIN_3D_AN',MDB1D_SFC_RAIN_3D_AN,it,rc)
  CALL cmdb_REG('sfc_snow_3d_an@ssmi','MDB1D_SFC_SNOW_3D_AN',MDB1D_SFC_SNOW_3D_AN,it,rc)
  CALL cmdb_REG('simno_conv_1dvar@ssmi', 'MDB1DNIS', MDB1DNIS, it, rc)
  CALL cmdb_REG('sigma0_qf@scatt_body', 'MDBSCS0Q', MDBSCS0Q, it, rc)
  CALL cmdb_REG('sigma0_sm@scatt_body', 'MDBSCSM', MDBSCSM, it, rc)
  CALL cmdb_REG('sitedep@hdr', 'MDBSTD', MDBSTD, it, rc)
  CALL cmdb_REG('skintemp_1@ssmi', 'MDB1BSTS', MDB1BSTS, it, rc)
  CALL cmdb_REG('snow_ice_indicator@reo3', 'MDBAERSII', MDBAERSII, it, rc)
  CALL cmdb_REG('soilmoist_sd@scatt_body', 'MDBSCSMS', MDBSCSMS, it, rc)
  CALL cmdb_REG('soilmoist_cf@scatt_body', 'MDBSCSMC', MDBSCSMC, it, rc)
  CALL cmdb_REG('soilmoist_pf@scatt_body', 'MDBSCSMP', MDBSCSMP, it, rc)
  CALL cmdb_REG('solar_azimuth@sat', 'MDB_solar_azimuth_AT_sat', MDB_SOLAR_AZIMUTH_AT_SAT, it, rc)
  CALL cmdb_REG('solar_zenith@sat', 'MDB_solar_zenith_AT_sat', MDB_SOLAR_ZENITH_AT_SAT, it, rc)
  CALL cmdb_REG('solar_elevation@reo3', 'MDBRO3SOE', MDBRO3SOE, it, rc)
  CALL cmdb_REG('sonde_type@hdr', 'MDB_sonde_type_AT_hdr', MDB_SONDE_TYPE_AT_HDR, it, rc)
  CALL cmdb_REG('flight_phase@hdr', 'MDB_FLIGHT_PHASE_AT_HDR', MDB_FLIGHT_PHASE_AT_HDR, it, rc)
  CALL cmdb_REG('sortbox@hdr', 'MDBBOX', MDBBOX, it, rc)
  CALL cmdb_REG('source@desc', 'MDB_source_AT_desc', MDB_SOURCE_AT_DESC, it, rc)
  CALL cmdb_REG('source@hdr', 'MDB_source_AT_hdr', MDB_SOURCE_AT_HDR, it, rc)
  CALL cmdb_REG('stalt@hdr', 'MDBALT', MDBALT, it, rc)
  CALL cmdb_REG('stalt@radar_station', 'MDB_stalt_AT_radar_station', MDB_STALT_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('statid@hdr', 'MDBSID', MDBSID, it, rc)
  CALL cmdb_REG('station_type@hdr', 'MDB_station_type_AT_hdr', MDB_STATION_TYPE_AT_HDR, it, rc)
  CALL cmdb_REG('datum_status@body', 'MDBDSTA', MDBDSTA, it, rc)
  CALL cmdb_REG('report_status@hdr', 'MDBRST', MDBRST, it, rc)
  CALL cmdb_REG('subclass@hdr', 'MDB_subclass_AT_hdr', MDB_SUBCLASS_AT_HDR, it, rc)
  CALL cmdb_REG('subseqno@hdr', 'MDB_subseqno_AT_hdr', MDB_SUBSEQNO_AT_HDR, it, rc)
  CALL cmdb_REG('subsetno@hdr', 'MDB_subsetno_AT_hdr', MDB_SUBSETNO_AT_HDR, it, rc)
  CALL cmdb_REG('subtype@hdr', 'MDB_subtype_AT_hdr', MDB_SUBTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('subtype@poolmask', 'MDB_subtype_AT_poolmask', MDB_SUBTYPE_AT_POOLMASK, it, rc)
  CALL cmdb_REG('surface_height@reo3', 'MDB_sfc_height_AT_REO3', MDB_sfc_height_AT_REO3, it, rc)
  CALL cmdb_REG('surface_type_indicator@reo3', 'MDBAERSTF', MDBAERSTF, it, rc)
  CALL cmdb_REG('surfemiss@body', 'MDB_surfemiss_AT_body', MDB_SURFEMISS_AT_BODY, it, rc)
  CALL cmdb_REG('surfpress_1@ssmi', 'MDB1BPS', MDB1BPS, it, rc)
  CALL cmdb_REG('target@index', 'MDB_target_AT_index', MDB_TARGET_AT_INDEX, it, rc)
  CALL cmdb_REG('tausfc@body', 'MDB_tausfc_AT_body', MDB_TAUSFC_AT_BODY, it, rc)
  CALL cmdb_REG('report_tbflag@smos','MDB_TB_FLAG_SMOS',MDB_TB_FLAG_SMOS,it,rc)
  CALL cmdb_REG('tcwv_fg@ssmi_body','MDB1BPWS',MDB1BPWS,it,rc)
  CALL cmdb_REG('tcwv_fg_err@ssmi_body','MDB1DREP',MDB1DREP,it,rc)
  CALL cmdb_REG('tbvalue@smos','MDB_TBVALUE_SMOS',MDB_TBVALUE_SMOS, it, rc)
  CALL cmdb_REG('temp_1@ssmi_body', 'MDB1DVBT', MDB1DVBT, it, rc)
  CALL cmdb_REG('temp_2@ssmi_body', 'MDB1DVAT', MDB1DVAT, it, rc)
  CALL cmdb_REG('temp_1@radar_body', 'MDB_temp1_AT_radar_body', MDB_TEMP1_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('temp_2@radar_body', 'MDB_temp2_AT_radar_body', MDB_TEMP2_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('temp_1dv@radar_body', 'MDB_temp_1dv_AT_radar_body', MDB_TEMP_1DV_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('thinbox@hdr', 'MDB_thinbox_AT_hdr', MDB_THINBOX_AT_HDR, it, rc)
  CALL cmdb_REG('time@hdr', 'MDBETM', MDBETM, it, rc)
  CALL cmdb_REG('time@radar_body', 'MDB_time_AT_radar_body', MDB_TIME_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('topo_complex@scatt_body', 'MDBSCSMT', MDBSCSMT, it, rc)
  CALL cmdb_REG('trlat@hdr', 'MDBTLA', MDBTLA, it, rc)
  CALL cmdb_REG('trlon@hdr', 'MDBTLO', MDBTLO, it, rc)
  CALL cmdb_REG('tropo@co2_sink', 'MDB_tropo_AT_co2_sink', MDB_TROPO_AT_CO2_SINK, it, rc)
  CALL cmdb_REG('timeslot@index', 'MDB_tslot_AT_index', MDB_TSLOT_AT_INDEX, it, rc)
  CALL cmdb_REG('timeslot@poolmask', 'MDB_tslot_AT_poolmask', MDB_TSLOT_AT_POOLMASK, it, rc)
  CALL cmdb_REG('thinningtimekey@hdr', 'MDB_thinningtimekey_AT_hdr', MDB_THINNINGTIMEKEY_AT_HDR, it, rc)
  CALL cmdb_REG('timeslot@timeslot_index', 'MDB_timeslot_AT_timeslot_index', MDB_TIMESLOT_AT_TIMESLOT_INDEX, it, rc)
  CALL cmdb_REG('type@radar_station', 'MDB_type_AT_radar_station', MDB_TYPE_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('typesurf@radiance', 'MDB_TYPESURF_AT_RADIANCE', MDB_TYPESURF_AT_RADIANCE, it, rc)
  CALL cmdb_REG('undulation@hdr', 'MDB_UNDULATION', MDB_UNDULATION, it, rc)
  CALL cmdb_REG('varno@body', 'MDBVNM', MDBVNM, it, rc)
  CALL cmdb_REG('version@desc', 'MDB_version_AT_desc', MDB_VERSION_AT_DESC, it, rc)
  CALL cmdb_REG('vertco_type@body', 'MDBVCO', MDBVCO, it, rc)
  CALL cmdb_REG('wetland_fraction@scatt_body', 'MDBSCSMW', MDBSCSMW, it, rc)
  CALL cmdb_REG('windspeed10m@modsurf', 'MDB_WINDSPEED10M', MDB_WINDSPEED10M, it, rc)
  CALL cmdb_REG('wvc_qf@scatt', 'MDB_wvc_qf', MDB_WVC_QF, it, rc)
  CALL cmdb_REG('zenith@sat','MDB_zenith_AT_sat',MDB_ZENITH_AT_SAT, it, rc)
  CALL cmdb_REG('zone@hdr', 'MDB_zone_AT_hdr', MDB_ZONE_AT_HDR, it, rc)

!-----------------------------------------------
!-- New entries in ALPHABETICAL order, please !!
!-----------------------------------------------

  CALL cmdb_VECREG('LINK(allsky)@radiance', 'MLNK_radiance2allsky', MLNK_RADIANCE2ALLSKY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(allsky_body)@allsky', 'MLNK_allsky2allsky_body', MLNK_ALLSKY2ALLSKY_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(surfemiss_body)@surfemiss', 'MLNK_surfemiss2surfemiss_body', &
                 & MLNK_SURFEMISS2SURFEMISS_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(atovs)@sat', 'MLNK_sat2atovs', MLNK_SAT2ATOVS, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(atovs_pred)@atovs', 'MLNK_atovs2atovs_pred', MLNK_ATOVS2ATOVS_PRED, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(atovs_body)@atovs', 'MLNK_atovs2atovs_body', MLNK_ATOVS2ATOVS_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(auxiliary)@hdr', 'MLNK_hdr2auxiliary', MLNK_HDR2AUXILIARY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(auxiliary_body)@auxiliary', 'MLNK_auxiliary2auxiliary_body', &
                 & MLNK_AUXILIARY2AUXILIARY_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(body)@hdr', 'MLNK_hdr2body', MLNK_HDR2BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(bufr)@hdr', 'MLNK_hdr2bufr', MLNK_HDR2BUFR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(co2_sink)@radiance', 'MLNK_radiance2co2_sink', MLNK_RADIANCE2CO2_SINK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(cloud_sink)@radiance', 'MLNK_radiance2cloud_sink', MLNK_RADIANCE2CLOUD_SINK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(errstat)@hdr', 'MLNK_hdr2errstat', MLNK_HDR2ERRSTAT, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(hdr)@desc', 'MLNK_desc2hdr', MLNK_DESC2HDR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(hdr)@index', 'MLNK_index2hdr', MLNK_INDEX2HDR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(iasi)@radiance', 'MLNK_radiance2iasi', MLNK_RADIANCE2IASI, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(index)@timeslot_index', 'MLNK_timeslot_index2index', MLNK_TIMESLOT_INDEX2INDEX, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(limb)@sat', 'MLNK_sat2limb', MLNK_SAT2LIMB, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(modsurf)@hdr', 'MLNK_hdr2modsurf', MLNK_HDR2MODSURF, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(poolmask)@desc', 'MLNK_desc2poolmask', MLNK_DESC2POOLMASK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radar_station)@sat', 'MLNK_sat2radar_station', MLNK_SAT2RADAR_STATION, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radar)@sat', 'MLNK_sat2radar', MLNK_SAT2RADAR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radar_body)@radar', 'MLNK_radar2radar_body', MLNK_RADAR2RADAR_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radiance)@sat', 'MLNK_sat2radiance', MLNK_SAT2RADIANCE, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(reo3)@sat', 'MLNK_sat2reo3', MLNK_SAT2REO3, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(sat)@hdr', 'MLNK_hdr2sat', MLNK_HDR2SAT, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(satob)@sat', 'MLNK_sat2satob', MLNK_SAT2SATOB, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(scatt)@sat', 'MLNK_sat2scatt', MLNK_SAT2SCATT, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(scatt_body)@scatt', 'MLNK_scatt2scatt_body', MLNK_SCATT2SCATT_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(cloud_sink)@radiance', 'MLNK_radiance2cloud_sink', MLNK_RADIANCE2CLOUD_SINK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(smos)@sat', 'MLNK_sat2smos', MLNK_SAT2SMOS, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(ssmi)@sat', 'MLNK_sat2ssmi', MLNK_SAT2SSMI, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(ssmi_body)@ssmi', 'MLNK_ssmi2ssmi_body', MLNK_SSMI2SSMI_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(reo3_body)@reo3', 'MLNK_reo32reo3_body', MLNK_REO32REO3_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(surfemiss)@radiance', 'MLNK_radiance2surfemiss', MLNK_RADIANCE2SURFEMISS, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(timeslot_index)@desc', 'MLNK_desc2timeslot_index', MLNK_DESC2TIMESLOT_INDEX, 1, 2, it, rc)
  CALL cmdb_VECREG('apak@reo3_body','MDB_apak_AT_reo3_body',MDB_APAK_AT_REO3_BODY,1,JPMX_AK,it,rc)
  CALL cmdb_VECREG('aux@body', 'MDB_aux_AT_body', MDB_AUX_AT_BODY, 1, JP_NUMAUX, it, rc)
  CALL cmdb_VECREG('cc@ssmi_body','MDB_cc_AT_ssmi_body',MDB_CC_AT_SSMI_BODY,1,2,it,rc)
  CALL cmdb_VECREG('ciw@ssmi_body','MDB_ciw_AT_ssmi_body',MDB_CIW_AT_SSMI_BODY,1,2,it,rc)
  CALL cmdb_VECREG('cloud_index@limb','MDB_cloud_index_AT_limb',MDB_CLOUD_INDEX_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)
  CALL cmdb_VECREG('clw@ssmi_body','MDB_clw_AT_ssmi_body',MDB_CLW_AT_SSMI_BODY,1,2,it,rc)
  CALL cmdb_VECREG('co2_s@co2_sink', 'MDB_co2_s_AT_co2_sink', MDB_CO2_S_AT_CO2_SINK, 1, KNMXUPD, it, rc)
  CALL cmdb_VECREG('co2_t@co2_sink', 'MDB_co2_t_AT_co2_sink', MDB_CO2_T_AT_CO2_SINK, 1, KNMXUPD, it, rc)
  CALL cmdb_VECREG('ctop@cloud_sink', 'MDB_ctop_AT_cloud_sink', MDB_CTOP_AT_CLOUD_SINK, 1, KNMXUPD, it, rc)
  CALL cmdb_VECREG('camt@cloud_sink', 'MDB_camt_AT_cloud_sink', MDB_CAMT_AT_CLOUD_SINK, 1, KNMXUPD, it, rc)
  CALL cmdb_VECREG('duplseqno@hdr', 'MDB_duplseqno_AT_hdr', MDB_DUPLSEQNO_AT_HDR, 1, JP_MAXDUPL, it, rc)
  CALL cmdb_VECREG('fulldesc@desc', 'MDB_fulldesc_AT_desc', MDB_FULLDESC_AT_DESC, 1, JP_MAXDESC, it, rc)
  CALL cmdb_VECREG('obs_corr_ev@errstat','MDB_obscorev_AT_errstat', MDB_OBSCOREV_AT_ERRSTAT, 1, JP_NUMEV, it, rc)
  CALL cmdb_VECREG('iwp@ssmi','MDB1D_IWP',MDB1D_IWP,1,4,it,rc)
  CALL cmdb_VECREG('cwp@ssmi','MDB1D_CWP',MDB1D_CWP,1,4,it,rc)
  CALL cmdb_VECREG('pak@reo3_body','MDB_pak_AT_reo3_body',MDB_PAK_AT_REO3_BODY,1,JPMX_AK,it,rc)
  CALL cmdb_VECREG('prec_cv@ssmi','MDB_prec_cv_AT_ssmi',MDB_PREC_CV_AT_SSMI,1,2,it,rc)
  CALL cmdb_VECREG('prec_st@ssmi','MDB_prec_st_AT_ssmi',MDB_PREC_ST_AT_SSMI,1,2,it,rc)
  CALL cmdb_VECREG('ptan@limb','MDB_ptan_AT_limb',MDB_PTAN_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)
  CALL cmdb_VECREG('qmod@radar','MDB_qmod_AT_radar',MDB_QMOD_AT_RADAR,1,JPMX_RADAR_NIV,it,rc)
  CALL cmdb_VECREG('rain@ssmi_body','MDB_rain_AT_ssmi_body',MDB_RAIN_AT_SSMI_BODY,1,2,it,rc)
  CALL cmdb_VECREG('rwp@ssmi','MDB1D_RWP',MDB1D_RWP,1,4,it,rc)
  CALL cmdb_VECREG('report_description@hdr', 'MDB_report_description_AT_hdr', MDB_REPORT_DESCRIPTION_AT_HDR, 1, 4, it, rc)
  CALL cmdb_VECREG('report_aux@auxiliary', 'MDB_aux_AT_auxiliary', MDB_AUX_AT_AUXILIARY, 1, JP_NUMAUX, it, rc)
  CALL cmdb_VECREG('datum_aux@auxiliary_body', 'MDB_aux_AT_auxiliary_body', &
                 & MDB_AUX_AT_AUXILIARY_BODY, 1, JP_NUMAUX, it, rc)
  CALL cmdb_VECREG('skintemp@atovs_pred', 'MDB1BCPTS1', MDB1BCPTS1, 1, KNMXUPD, it, rc)
  CALL cmdb_VECREG('snow@ssmi_body','MDB_snow_AT_ssmi_body',MDB_SNOW_AT_SSMI_BODY,1,2,it,rc)
  CALL cmdb_VECREG('swp@ssmi','MDB1D_SWP',MDB1D_SWP,1,4,it,rc)
  CALL cmdb_VECREG('thinningkey@hdr','MDB_thinningkey_AT_hdr',MDB_THINNINGKEY_AT_HDR,1,JP_NUMTHBOX, it, rc)
  CALL cmdb_VECREG('thtan@limb','MDB_thtan_AT_limb',MDB_THTAN_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)
  CALL cmdb_VECREG('u10m@ssmi', 'MDB1BSUS', MDB1BSUS, 1, 2, it, rc)
  CALL cmdb_VECREG('v10m@ssmi', 'MDB1BSVS', MDB1BSVS, 1, 2, it, rc)
  CALL cmdb_VECREG('wak@reo3_body','MDB_wak_AT_reo3_body',MDB_WAK_AT_REO3_BODY,1,JPMX_AK,it,rc)
  CALL cmdb_VECREG('weight@satob','MDB_weight_AT_satob',MDB_WEIGHT_AT_SATOB,1,JPMX_SATOB_WEIGHT, it, rc)
  CALL cmdb_VECREG('window_rad@limb','MDB_window_rad_AT_limb',MDB_WINDOW_RAD_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)
  CALL cmdb_VECREG('zsimp@radar','MDB_zsimp_AT_radar',MDB_ZSIMP_AT_RADAR,1,JPMX_RADAR_NIV,it,rc)
  CALL cmdb_VECREG('ztan@limb','MDB_ztan_AT_limb',MDB_ZTAN_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)

!-----------------------------------------------
!-- New entries in ALPHABETICAL order, please !!
!-----------------------------------------------

  do jup=1,KNMXUPD
    CALL append_num(CLvarname, 'LINKOFFSET(update_', jup)
    CALL append_num(CLmdbname, 'MLNK_hdr2update(1,', jup)
    clinfo1 = trim(CLvarname)//')@hdr'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_HDR2UPDATE(1,jup), it, rc)

    CALL append_num(CLvarname, 'LINKLEN(update_', jup)
    CALL append_num(CLmdbname, 'MLNK_hdr2update(2,', jup)
    clinfo1 = trim(CLvarname)//')@hdr'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_HDR2UPDATE(2,jup), it, rc)

    CALL append_num(CLvarname, 'initial@update_', jup)
    CALL append_num(CLmdbname, 'MDBIOM0(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDBIOM0(jup), it, rc)

    CALL append_num(CLvarname, 'hires@update_', jup)
    CALL append_num(CLmdbname, 'MDBIFC1(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDBIFC1(jup), it, rc)

    CALL append_num(CLvarname, 'lores@update_', jup)
    CALL append_num(CLmdbname, 'MDBIFC2(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDBIFC2(jup), it, rc)

    CALL append_num(CLvarname, 'final@update_', jup)
    CALL append_num(CLmdbname, 'MDBIOMN(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDBIOMN(jup), it, rc)

    do jiter=1,2 ! Yannick - Note: hardcoded #2 ;-(
!     By definition: Assuming jiter & jup are integers and
!     jiter >= 0 & jup >= 0
!     obs_diags[jiter]@update[jup] :== obs_diags_jiter@update_jup
      CALL append_num(CLvarname, 'obs_diags_', jiter)
      CALL append_num(CLvarname, trim(CLvarname)//'@update_', jup)
!     Will be mapped to MDB_OBS_DIAGS(jiter,jup); see ifs/common/yomdb_*.h -files
      CALL append_num(CLmdbname, 'MDB_OBS_DIAGS(',jiter)
      CALL append_num(CLmdbname, trim(CLmdbname)//',',jup)
!     The mapping :
      clinfo2 = trim(CLmdbname)//')'
      CALL cmdb_REG(CLvarname, clinfo2, MDB_OBS_DIAGS(jiter,jup), it, rc)
    enddo
  enddo

! ENKF entries
  do jup=1, KNMXENKF
    CALL append_num(CLvarname, 'LINKOFFSET(enkf_', jup)
    CALL append_num(CLmdbname, 'MLNK_hdr2enkf(1,', jup)
    clinfo1 = trim(CLvarname)//')@hdr'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_HDR2ENKF(1,jup), it, rc)

    CALL append_num(CLvarname, 'LINKLEN(enkf_', jup)
    CALL append_num(CLmdbname, 'MLNK_hdr2enkf(2,', jup)
    clinfo1 = trim(CLvarname)//')@hdr'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_HDR2ENKF(2,jup), it, rc)

    CALL append_num(CLvarname, 'member@enkf_', jup)
    CALL append_num(CLmdbname, 'MDB_MEMBER_AT_ENKF(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_MEMBER_AT_ENKF(jup), it, rc)

    CALL append_num(CLvarname, 'hprior@enkf_', jup)
    CALL append_num(CLmdbname, 'MDB_HPRIOR_AT_ENKF(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_HPRIOR_AT_ENKF(jup), it, rc)

  end do 
  CALL unmapdb(it)
enddo ! do it = 1, inumt

IMXUPD_saved = KNMXUPD
IMXENKF_saved = KNMXENKF
LL_called = .TRUE.

if (ODBMP_myproc == 1) then
  CALL cmdb_debug(0, 'INITMDB: After registrations')
  CALL cODB_getenv('ODB_MDB_PRINT', env)
  if (env /= ' ') then
    call cmdb_print(6, 'INITMDB: After regs', 0, -1, rc)
  endif
endif

IF (LHOOK) CALL DR_HOOK('INITMDB',1,ZHOOK_HANDLE)
END SUBROUTINE INITMDB
