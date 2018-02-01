#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE INITMDB(KNMXUPD, KNMXENKF, KNMXENDA, KNMXFCDIAG)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE PARCMA
USE odbmp   , ONLY : ODBMP_myproc
USE OML_MOD , ONLY : OML_MAX_THREADS
IMPLICIT NONE

#include "append_num.h"
#include "cmdb_reg.h"
#include "cmdb_vecreg.h"

#include "unmapdb.intfb.h"

INTEGER(KIND=JPIM), intent(in) :: KNMXUPD, KNMXENKF, KNMXENDA, KNMXFCDIAG
INTEGER(KIND=JPIM),save :: IMXUPD_saved = 0
INTEGER(KIND=JPIM),save :: IMXENKF_saved = 0
INTEGER(KIND=JPIM),save :: IMXENDA_saved = 0
INTEGER(KIND=JPIM),save :: IMXFCDIAG_saved = 0
logical, save :: LL_called = .FALSE.
INTEGER(KIND=JPIM) :: rc, jup, jiter
character(len=64) :: CLvarname, CLmdbname
character(len=256) :: clinfo1, clinfo2
character(len=10) ::  env
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "yomdb_defs.h"
#include "inumtdef.h"

IF (LHOOK) CALL DR_HOOK('INITMDB',0,ZHOOK_HANDLE)
IF (IMXUPD_saved /= KNMXUPD) LL_called = .FALSE.
IF (IMXENKF_saved /= KNMXENKF) LL_called = .FALSE.
IF (IMXENDA_saved /= KNMXENDA) LL_called = .FALSE.
IF (IMXFCDIAG_saved /= KNMXFCDIAG) LL_called = .FALSE.
IF (LL_called .AND. LHOOK) CALL DR_HOOK('INITMDB',1,ZHOOK_HANDLE)
IF (LL_called) RETURN

do it = 1, inumt
!!  CALL cmdb_REG('@', 'MDB_AT_', MDB_AT_, it, rc)

!-----------------------------------------------
!-- New entries in ALPHABETICAL order, please !!
!-----------------------------------------------

! Aeolus_hdr, scalars
  CALL cmdb_REG('aeolus_hdrflag@aeolus_hdr', 'MDB_aeo_hdrflag_AT_aeolus_hdr', MDB_AEO_HDRFLAG_AT_AEOLUS_HDR, it, rc)
  CALL cmdb_REG('azimuth@sat','MDB_azimuth_AT_sat',MDB_AZIMUTH_AT_SAT, it, rc)

! Aeolus_hdr, links
  CALL cmdb_VECREG('LINK(aeolus_hdr)@sat', 'MLNK_sat2aeolus_hdr', MLNK_SAT2AEOLUS_HDR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(aeolus_auxmet)@aeolus_hdr', 'MLNK_aeolus_hdr2aeolus_auxmet', &
           & MLNK_AEOLUS_HDR2AEOLUS_AUXMET, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(aeolus_l2c)@aeolus_hdr', 'MLNK_aeolus_hdr2aeolus_l2c', &
           & MLNK_AEOLUS_HDR2AEOLUS_L2C, 1, 2, it, rc)

! Aeolus_auxmet, all scalars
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

! Aeolus_l2c, all scalars
  CALL cmdb_REG('hlos_ob_err@aeolus_l2c', 'MDB_hlos_ob_err_AT_aeolus_l2c',  MDB_HLOS_OB_ERR_AT_AEOLUS_L2C, it, rc)
  CALL cmdb_REG('hlos_fg@aeolus_l2c', 'MDB_hlos_fg_AT_aeolus_l2c',  MDB_HLOS_FG_AT_AEOLUS_L2C, it, rc)     
  CALL cmdb_REG('u_fg@aeolus_l2c', 'MDB_u_fg_AT_aeolus_l2c',  MDB_U_FG_AT_AEOLUS_L2C, it, rc)       
  CALL cmdb_REG('u_fg_err@aeolus_l2c', 'MDB_u_fg_err_AT_aeolus_l2c',  MDB_U_FG_ERR_AT_AEOLUS_L2C, it, rc)   
  CALL cmdb_REG('v_fg@aeolus_l2c', 'MDB_v_fg_AT_aeolus_l2c',  MDB_V_FG_AT_AEOLUS_L2C, it, rc)         
  CALL cmdb_REG('v_fg_err@aeolus_l2c', 'MDB_v_fg_err_AT_aeolus_l2c',  MDB_V_FG_ERR_AT_AEOLUS_L2C, it, rc)  
  CALL cmdb_REG('hlos_fg_err@aeolus_l2c', 'MDB_hlos_fg_err_AT_aeolus_l2c',  MDB_HLOS_FG_ERR_AT_AEOLUS_L2C, it, rc)   
  CALL cmdb_REG('hlos_an@aeolus_l2c', 'MDB_hlos_an_AT_aeolus_l2c',  MDB_HLOS_AN_AT_AEOLUS_L2C, it, rc)     
  CALL cmdb_REG('hlos_an_err@aeolus_l2c', 'MDB_hlos_an_err_AT_aeolus_l2c',  MDB_HLOS_AN_ERR_AT_AEOLUS_L2C, it, rc)  
  CALL cmdb_REG('u_an@aeolus_l2c', 'MDB_u_an_AT_aeolus_l2c',  MDB_U_AN_AT_AEOLUS_L2C, it, rc)         
  CALL cmdb_REG('v_an@aeolus_l2c', 'MDB_v_an_AT_aeolus_l2c',  MDB_V_AN_AT_AEOLUS_L2C, it, rc)    

! Aeolus end

  CALL cmdb_REG('abnob@index', 'MDB_abnob_AT_index', MDB_ABNOB_AT_INDEX, it, rc)
  CALL cmdb_REG('albedo@modsurf', 'MDB_ALBEDO', MDB_ALBEDO, it, rc)
  CALL cmdb_REG('an_depar@body', 'MDBOMN', MDBOMN, it, rc)
  CALL cmdb_REG('an_depar@surfbody_feedback', 'MDBOMN', MDBOMN, it, rc)
  CALL cmdb_REG('actual_depar@body', 'MDB_ACTUAL_DEPAR', MDB_ACTUAL_DEPAR, it, rc)
  CALL cmdb_REG('actual_ndbiascorr@body', 'MDB_ACTUAL_NDBIASCORR', MDB_ACTUAL_NDBIASCORR, it, rc)
  CALL cmdb_REG('anaprop@radar_body', 'MDB_anaprop_AT_radar_body', MDB_ANAPROP_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('andate@desc', 'MDB_andate_AT_desc', MDB_ANDATE_AT_DESC, it, rc)
  CALL cmdb_REG('anemoht@conv', 'MDB_ANEMOHT_AT_CONV', MDB_ANEMOHT_AT_CONV, it, rc)
  CALL cmdb_REG('datum_anflag@body', 'MDBFLG', MDBFLG, it, rc)
  CALL cmdb_REG('an_sens_obs@body', 'MDBASO', MDBASO, it, rc)
  CALL cmdb_REG('antenht@radar_station', 'MDB_antenht_AT_radar_station', MDB_ANTENHT_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('antime@desc', 'MDB_antime_AT_desc', MDB_ANTIME_AT_DESC, it, rc)

  CALL cmdb_REG('avhrr_num_clusters@collocated_imager_information', 'MDB_avhrr_num_clusters',&
       MDB_AVHRR_NUM_CLUSTERS, it, rc)
  CALL cmdb_REG('avhrr_max_cluster@collocated_imager_information', 'MDB_avhrr_max_cluster',&
       MDB_AVHRR_MAX_CLUSTER, it, rc)
  CALL cmdb_REG('avhrr_mean_ir@collocated_imager_information', 'MDB_avhrr_mean_ir',&
       MDB_AVHRR_MEAN_IR, it, rc)
  CALL cmdb_REG('avhrr_mean_vis@collocated_imager_information', 'MDB_avhrr_mean_vis',&
       MDB_AVHRR_MEAN_VIS, it, rc)
  CALL cmdb_REG('avhrr_stddev_ir@collocated_imager_information', 'MDB_avhrr_stddev_ir',&
       MDB_AVHRR_STDDEV_IR, it, rc)
  CALL cmdb_REG('avhrr_stddev_vis@collocated_imager_information', 'MDB_avhrr_stddev_vis',&
       MDB_AVHRR_STDDEV_VIS, it, rc)
  CALL cmdb_REG('avhrr_coldest_cluster_ir@collocated_imager_information', &
       'MDB_avhrr_cold_cluster',&
       MDB_AVHRR_COLD_CLUSTER, it, rc)
  CALL cmdb_REG('avhrr_warmest_cluster_ir@collocated_imager_information', &
       'MDB_avhrr_warm_cluster',&
       MDB_AVHRR_WARM_CLUSTER, it, rc)
  CALL cmdb_REG('avhrr_largest_cluster_ir@collocated_imager_information', &
       'MDB_avhrr_larg_cluster',&
       MDB_AVHRR_LARG_CLUSTER, it, rc)
  CALL cmdb_REG('avhrr_cloud_flag@collocated_imager_information', &
       'MDB_avhrr_cloud_flag', MDB_AVHRR_CLOUD_FLAG, it, rc)
  CALL cmdb_REG('avhrr_fg_ir1@collocated_imager_information', &
       'MDB_avhrr_fg_ir1', MDB_AVHRR_FG_IR1, it, rc)
  CALL cmdb_REG('avhrr_fg_ir2@collocated_imager_information', &
       'MDB_avhrr_fg_ir2', MDB_AVHRR_FG_IR2, it, rc)
  CALL cmdb_REG('avhrr_frac_cl1@collocated_imager_information', &
       'MDB_avhrr_frac_cl1', MDB_AVHRR_FRAC_CL1, it, rc)
  CALL cmdb_REG('avhrr_frac_cl2@collocated_imager_information', &
       'MDB_avhrr_frac_cl2', MDB_AVHRR_FRAC_CL2, it, rc)
  CALL cmdb_REG('avhrr_frac_cl3@collocated_imager_information', &
       'MDB_avhrr_frac_cl3', MDB_AVHRR_FRAC_CL3, it, rc)
  CALL cmdb_REG('avhrr_frac_cl4@collocated_imager_information', &
       'MDB_avhrr_frac_cl4', MDB_AVHRR_FRAC_CL4, it, rc)
  CALL cmdb_REG('avhrr_frac_cl5@collocated_imager_information', &
       'MDB_avhrr_frac_cl5', MDB_AVHRR_FRAC_CL5, it, rc)
  CALL cmdb_REG('avhrr_frac_cl6@collocated_imager_information', &
       'MDB_avhrr_frac_cl6', MDB_AVHRR_FRAC_CL6, it, rc)
  CALL cmdb_REG('avhrr_frac_cl7@collocated_imager_information', &
       'MDB_avhrr_frac_cl7', MDB_AVHRR_FRAC_CL7, it, rc)
  CALL cmdb_REG('avhrr_m_ir1_cl1@collocated_imager_information', &
       'MDB_avhrr_m_ir1_cl1', MDB_AVHRR_M_IR1_CL1, it, rc)
  CALL cmdb_REG('avhrr_m_ir1_cl2@collocated_imager_information', &
       'MDB_avhrr_m_ir1_cl2', MDB_AVHRR_M_IR1_CL2, it, rc)
  CALL cmdb_REG('avhrr_m_ir1_cl3@collocated_imager_information', &
       'MDB_avhrr_m_ir1_cl3', MDB_AVHRR_M_IR1_CL3, it, rc)
  CALL cmdb_REG('avhrr_m_ir1_cl4@collocated_imager_information', &
       'MDB_avhrr_m_ir1_cl4', MDB_AVHRR_M_IR1_CL4, it, rc)
  CALL cmdb_REG('avhrr_m_ir1_cl5@collocated_imager_information', &
       'MDB_avhrr_m_ir1_cl5', MDB_AVHRR_M_IR1_CL5, it, rc)
  CALL cmdb_REG('avhrr_m_ir1_cl6@collocated_imager_information', &
       'MDB_avhrr_m_ir1_cl6', MDB_AVHRR_M_IR1_CL6, it, rc)
  CALL cmdb_REG('avhrr_m_ir1_cl7@collocated_imager_information', &
       'MDB_avhrr_m_ir1_cl7', MDB_AVHRR_M_IR1_CL7, it, rc)
  CALL cmdb_REG('avhrr_m_ir2_cl1@collocated_imager_information', &
       'MDB_avhrr_m_ir2_cl1', MDB_AVHRR_M_IR2_CL1, it, rc)
  CALL cmdb_REG('avhrr_m_ir2_cl2@collocated_imager_information', &
       'MDB_avhrr_m_ir2_cl2', MDB_AVHRR_M_IR2_CL2, it, rc)
  CALL cmdb_REG('avhrr_m_ir2_cl3@collocated_imager_information', &
       'MDB_avhrr_m_ir2_cl3', MDB_AVHRR_M_IR2_CL3, it, rc)
  CALL cmdb_REG('avhrr_m_ir2_cl4@collocated_imager_information', &
       'MDB_avhrr_m_ir2_cl4', MDB_AVHRR_M_IR2_CL4, it, rc)
  CALL cmdb_REG('avhrr_m_ir2_cl5@collocated_imager_information', &
       'MDB_avhrr_m_ir2_cl5', MDB_AVHRR_M_IR2_CL5, it, rc)
  CALL cmdb_REG('avhrr_m_ir2_cl6@collocated_imager_information', &
       'MDB_avhrr_m_ir2_cl6', MDB_AVHRR_M_IR2_CL6, it, rc)
  CALL cmdb_REG('avhrr_m_ir2_cl7@collocated_imager_information', &
       'MDB_avhrr_m_ir2_cl7', MDB_AVHRR_M_IR2_CL7, it, rc)
  CALL cmdb_REG('avhrr_stddev_ir2@collocated_imager_information', &
       'MDB_avhrr_stddev_ir2', MDB_AVHRR_STDDEV_IR2, it, rc)

  CALL cmdb_REG('azimuth@scatt_body', 'MDBSCBAA', MDBSCBAA, it, rc)
  CALL cmdb_REG('azimuth@radar_body', 'MDB_azimuth_AT_radar_body', MDB_AZIMUTH_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('bandwidth@ssmi_body', 'MDBSSCBW', MDBSSCBW, it, rc)
  CALL cmdb_REG('baroht@conv', 'MDB_BAROHT_AT_CONV', MDB_BAROHT_AT_CONV, it, rc)
  CALL cmdb_REG('beamwidth@radar_station', 'MDB_beamwidth_AT_radar_station', MDB_BEAMWIDTH_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('biascorr@body', 'MDBSSRB', MDBSSRB, it, rc)
  CALL cmdb_REG('biascorr@body', 'MDBTORB', MDBTORB, it, rc)
  CALL cmdb_REG('biascorr@body', 'MDBTORBA', MDBTORBA, it, rc)
  CALL cmdb_REG('bias_volatility@body','MDB_biasvolatility',MDB_BIASVOLATILITY, it, rc)
  CALL cmdb_REG('varbc_ix@body', 'MDB_varbc_ix_AT_body', MDB_VARBC_IX_AT_BODY, it, rc)
  CALL cmdb_REG('biascorr_fg@body', 'MDB_biascorr_fg_AT_body', MDB_BIASCORR_FG_AT_BODY, it, rc)
  CALL cmdb_REG('corr_version@radiance', 'MDB_CORR_VERSION_AT_RADIANCE', MDB_CORR_VERSION_AT_RADIANCE, it, rc)
  CALL cmdb_REG('datum_blacklist@body', 'MDBDBLE', MDBDBLE, it, rc)
  CALL cmdb_REG('report_blacklist@hdr', 'MDBRBLE', MDBRBLE, it, rc)
  CALL cmdb_REG('body_count@poolmask', 'MDB_body_count_AT_poolmask', MDB_BODY_COUNT_AT_POOLMASK, it, rc)
  CALL cmdb_REG('bufrtype@hdr', 'MDB_bufrtype_AT_hdr', MDB_BUFRTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('bufrtype@poolmask', 'MDB_bufrtype_AT_poolmask', MDB_BUFRTYPE_AT_POOLMASK, it, rc)
  CALL cmdb_REG('groupid@hdr', 'MDB_groupid_AT_hdr', MDB_GROUPID_AT_HDR, it, rc)
  CALL cmdb_REG('reportype@hdr', 'MDB_reportype_AT_hdr', MDB_REPORTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('asr_pcloudy@radiance', 'MDB_ASR_PCLOUDY', MDB_ASR_PCLOUDY, it, rc)
  CALL cmdb_REG('asr_pcloudy_low@radiance', 'MDB_ASR_PCLOUDY_LOW', MDB_ASR_PCLOUDY_LOW, it, rc)
  CALL cmdb_REG('asr_pcloudy_middle@radiance', 'MDB_ASR_PCLOUDY_MIDDLE', MDB_ASR_PCLOUDY_MIDDLE, it, rc)
  CALL cmdb_REG('asr_pcloudy_high@radiance', 'MDB_ASR_PCLOUDY_HIGH', MDB_ASR_PCLOUDY_HIGH, it, rc)
  CALL cmdb_REG('asr_pclear@radiance', 'MDB_ASR_PCLEAR', MDB_ASR_PCLEAR, it, rc)
  CALL cmdb_REG('cellno@scatt', 'MDBSCCNO', MDBSCCNO, it, rc)
  CALL cmdb_REG('chan_freq@satob', 'MDB_chan_freq_AT_satob', MDB_CHAN_FREQ_AT_SATOB, it, rc)
  CALL cmdb_REG('channel_qc@radiance_body','MDB_channel_qc_AT_radiance_body',MDB_CHANNEL_QC_AT_RADIANCE_BODY, it, rc)
  CALL cmdb_REG('checksum@hdr', 'MDB_checksum_AT_hdr', MDB_CHECKSUM_AT_HDR, it, rc)
  CALL cmdb_REG('collection_identifier@conv', 'MDB_cid_AT_conv', MDB_CID_AT_CONV, it, rc)
  CALL cmdb_REG('cld_fg_depar@radiance_body', 'MDB_cld_fg_depar', MDB_CLD_FG_DEPAR, it, rc)
  CALL cmdb_REG('tbclear@radiance_body', 'MDB_tbclear', MDB_TBCLEAR, it, rc)
  CALL cmdb_REG('cldcover@radiance', 'MDB_cldcover_AT_radiance', MDB_CLDCOVER_AT_RADIANCE, it, rc)
  CALL cmdb_REG('cldne_1@radiance', 'MDB_cldne1_AT_radiance', MDB_CLDNE1_AT_RADIANCE, it, rc)
  CALL cmdb_REG('cldne_2@radiance', 'MDB_cldne2_AT_radiance', MDB_CLDNE2_AT_RADIANCE, it, rc)
  CALL cmdb_REG('cldne_3@radiance', 'MDB_cldne3_AT_radiance', MDB_CLDNE3_AT_RADIANCE, it, rc)
  CALL cmdb_REG('cldptop_1@radiance', 'MDB_cldptop1_AT_radiance', MDB_CLDPTOP1_AT_RADIANCE, it, rc)
  CALL cmdb_REG('cldptop_2@radiance', 'MDB_cldptop2_AT_radiance', MDB_CLDPTOP2_AT_RADIANCE, it, rc)
  CALL cmdb_REG('cldptop_3@radiance', 'MDB_cldptop3_AT_radiance', MDB_CLDPTOP3_AT_RADIANCE, it, rc)
  CALL cmdb_REG('cloud_cover@resat', 'MDBRESATCLC', MDBRESATCLC, it, rc)
  CALL cmdb_REG('cloud_top_press@resat', 'MDBRESATCP', MDBRESATCP, it, rc)

  CALL cmdb_REG('codetype@poolmask', 'MDB_codetype_AT_poolmask', MDB_CODETYPE_AT_POOLMASK, it, rc)
  CALL cmdb_REG('cold_nedt@radiance_body', 'MDB_cold_nedt_AT_radiance_body',MDB_COLD_NEDT_AT_RADIANCE_BODY, it, rc)
  CALL cmdb_REG('comp_method@satob', 'MDBSBCMM', MDBSBCMM, it, rc)
  CALL cmdb_REG('cost@ssmi','MDB1D_cost',MDB1D_COST,it,rc)
  CALL cmdb_REG('country@conv', 'MDB_country_AT_conv', MDB_COUNTRY_AT_CONV, it, rc)
  CALL cmdb_REG('creaby@desc', 'MDB_creaby_AT_desc', MDB_CREABY_AT_DESC, it, rc)
  CALL cmdb_REG('creadate@desc', 'MDB_creadate_AT_desc', MDB_CREADATE_AT_DESC, it, rc)
  CALL cmdb_REG('creatime@desc', 'MDB_creatime_AT_desc', MDB_CREATIME_AT_DESC, it, rc)
  CALL cmdb_REG('csr_pclear@radiance_body', 'MDB_csr_pclear', MDB_CSR_PCLEAR, it, rc)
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
  CALL cmdb_REG('electron_count@smos', 'MDB_ECOUNT_SMOS', MDB_ECOUNT_SMOS, it, rc)
  CALL cmdb_REG('elevation@radar_body', 'MDB_elevation_AT_radar_body', MDB_ELEVATION_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('enda_member@desc', 'MDB_enda_member_AT_desc', MDB_ENDA_MEMBER_AT_DESC, it, rc)
  CALL cmdb_REG('enddate@timeslot_index', 'MDB_enddate_AT_timeslot_index', MDB_ENDDATE_AT_TIMESLOT_INDEX, it, rc)
  CALL cmdb_REG('endtime@timeslot_index', 'MDB_endtime_AT_timeslot_index', MDB_ENDTIME_AT_TIMESLOT_INDEX, it, rc)
  CALL cmdb_REG('entryno@body', 'MDBESQN', MDBESQN, it, rc)
  CALL cmdb_REG('epsg_1dvar@ssmi', 'MDB1DEPS', MDB1DEPS, it, rc)
  CALL cmdb_REG('error_in_h_assignment@satob','MDB_error_in_h_assignment_AT_satob',&
                 &                                     MDB_ERROR_IN_H_ASSIGNMENT_AT_SATOB,it,rc)
  CALL cmdb_REG('datum_event1@body', 'MDBDEV1', MDBDEV1, it, rc)
  CALL cmdb_REG('datum_sfc_event@surfbody_feedback', 'MDB_SFC_EVENT', MDB_SFC_EVENT, it, rc)
  CALL cmdb_REG('report_event1@hdr', 'MDBREV1', MDBREV1, it, rc)
  CALL cmdb_REG('datum_event2@body', 'MDBDEV2', MDBDEV2, it, rc)
  CALL cmdb_REG('report_event2@hdr', 'MDBREV2', MDBREV2, it, rc)
  CALL cmdb_REG('expver@desc', 'MDB_expver_AT_desc', MDB_EXPVER_AT_DESC, it, rc)
  CALL cmdb_REG('class@desc', 'MDB_class_AT_desc', MDB_CLASS_AT_DESC, it, rc)
  CALL cmdb_REG('stream@desc', 'MDB_stream_AT_desc', MDB_STREAM_AT_DESC, it, rc)
  CALL cmdb_REG('type@desc', 'MDB_type_AT_desc', MDB_TYPE_AT_DESC, it, rc)
  CALL cmdb_REG('fc_sens_obs@body', 'MDBFSO', MDBFSO, it, rc)
  CALL cmdb_REG('failure_1dvar@ssmi', 'MDB1DFIN', MDB1DFIN, it, rc)
  CALL cmdb_REG('faradey_rot_angle@smos','MDB_TB_FAR_SMOS',MDB_TB_FAR_SMOS,it,rc)
  CALL cmdb_REG('minim_status_1dvar@ssmi', 'MDB1DFIM', MDB1DFIM, it, rc)
  CALL cmdb_REG('failure_1dv@radar', 'MDB_failure_1dv_AT_radar', MDB_FAILURE_1DV_AT_RADAR, it, rc)
  CALL cmdb_REG('qc_a@body', 'MDB_qc_a', MDB_QC_A, it, rc)
  CALL cmdb_REG('qc_l@body', 'MDB_qc_l', MDB_QC_L, it, rc)
  CALL cmdb_REG('qc_pge@body', 'MDB_qc_pge', MDB_QC_PGE, it, rc)
  CALL cmdb_REG('fg_depar@body', 'MDBOMF', MDBOMF, it, rc)
  CALL cmdb_REG('fg_depar@surfbody_feedback', 'MDBOMF', MDBOMF, it, rc)
  CALL cmdb_REG('fg_error@errstat', 'MDBFGE', MDBFGE, it, rc)
  CALL cmdb_REG('eda_spread@errstat', 'MDB_EDA_SPREAD', MDB_EDA_SPREAD, it, rc)
! ALLSKY entries

  CALL cmdb_REG('fg_rain_rate@allsky', 'MDB_fg_rain_rate', MDB_FG_RAIN_RATE, it, rc)
  CALL cmdb_REG('fg_snow_rate@allsky', 'MDB_fg_snow_rate', MDB_FG_SNOW_RATE, it, rc)
  CALL cmdb_REG('fg_tcwv@allsky', 'MDB_fg_tcwv', MDB_FG_TCWV, it, rc)
  CALL cmdb_REG('fg_cwp@allsky', 'MDB_fg_cwp', MDB_FG_CWP, it, rc)
  CALL cmdb_REG('fg_iwp@allsky', 'MDB_fg_iwp', MDB_FG_IWP, it, rc)
  CALL cmdb_REG('fg_rwp@allsky', 'MDB_fg_rwp', MDB_FG_RWP, it, rc)
  CALL cmdb_REG('fg_swp@allsky', 'MDB_fg_swp', MDB_FG_SWP, it, rc)
  CALL cmdb_REG('fg_rttov_cld_fraction@allsky', 'MDB_fg_rttov_cld_frac', MDB_FG_RTTOV_CLD_FRAC, it, rc)
  CALL cmdb_REG('fg_theta700@allsky', 'MDB_fg_theta700', MDB_FG_THETA700, it, rc)
  CALL cmdb_REG('fg_thetasfc@allsky', 'MDB_fg_thetasfc', MDB_FG_THETASFC, it, rc)
  CALL cmdb_REG('fg_uth@allsky', 'MDB_fg_uth', MDB_FG_UTH, it, rc)

! ALLSKY entries
  CALL cmdb_REG('an_rain_rate@allsky', 'MDB_an_rain_rate', MDB_AN_RAIN_RATE, it, rc)
  CALL cmdb_REG('an_snow_rate@allsky', 'MDB_an_snow_rate', MDB_AN_SNOW_RATE, it, rc)
  CALL cmdb_REG('an_tcwv@allsky', 'MDB_an_tcwv', MDB_AN_TCWV, it, rc)
  CALL cmdb_REG('an_cwp@allsky', 'MDB_an_cwp', MDB_AN_CWP, it, rc)
  CALL cmdb_REG('an_iwp@allsky', 'MDB_an_iwp', MDB_AN_IWP, it, rc)
  CALL cmdb_REG('an_rwp@allsky', 'MDB_an_rwp', MDB_AN_RWP, it, rc)
  CALL cmdb_REG('an_swp@allsky', 'MDB_an_swp', MDB_AN_SWP, it, rc)
  CALL cmdb_REG('an_rttov_cld_fraction@allsky', 'MDB_an_rttov_cld_frac', MDB_AN_RTTOV_CLD_FRAC, it, rc)
  CALL cmdb_REG('an_theta700@allsky', 'MDB_an_theta700', MDB_AN_THETA700, it, rc)
  CALL cmdb_REG('an_thetasfc@allsky', 'MDB_an_thetasfc', MDB_AN_THETASFC, it, rc)
  CALL cmdb_REG('an_uth@allsky', 'MDB_an_uth', MDB_AN_UTH, it, rc)

  CALL cmdb_REG('final_obs_error@errstat', 'MDBFOE', MDBFOE, it, rc)
  CALL cmdb_REG('flgdyn@radar_body', 'MDB_flgdyn_AT_radar_body', MDB_FLGDYN_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('footprint_axis_1@smos', 'MDB_FOOTPR_AX1_SMOS', MDB_FOOTPR_AX1_SMOS, it, rc)
  CALL cmdb_REG('footprint_axis_2@smos', 'MDB_FOOTPR_AX2_SMOS', MDB_FOOTPR_AX2_SMOS, it, rc)
  CALL cmdb_REG('scanpos@resat', 'MDBRESATFOV', MDBRESATFOV, it, rc)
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

!*** new entries for radar rain rates
  CALL cmdb_REG('report_rrflag@gbrad','MDB_REPORT_RRFLAG', MDB_REPORT_RRFLAG, it, rc)
  CALL cmdb_REG('rrvalue@gbrad_body','MDB_RRVALUE', MDB_RRVALUE, it, rc)
  CALL cmdb_REG('rrvaluetl@gbrad_body','MDB_RRVALUETL', MDB_RRVALUETL, it, rc)
  CALL cmdb_REG('rrvaluead@gbrad_body','MDB_RRVALUEAD', MDB_RRVALUEAD, it, rc)
  
!*** new entries for rain gauge data
  CALL cmdb_REG('report_rrflag@raingg','MDB_REPORT_RRFLAG', MDB_REPORT_RRFLAG, it, rc)
  CALL cmdb_REG('rrvalue@raingg_body','MDB_RRVALUE', MDB_RRVALUE, it, rc)
  CALL cmdb_REG('rrvaluetl@raingg_body','MDB_RRVALUETL', MDB_RRVALUETL, it, rc)
  CALL cmdb_REG('rrvaluead@raingg_body','MDB_RRVALUEAD', MDB_RRVALUEAD, it, rc)
  CALL cmdb_REG('wdeff_bcorr@body','MDB_WDEFF_BCORR', MDB_WDEFF_BCORR, it, rc)

  CALL cmdb_REG('gp_dist@hdr','MDB_GP_DIST', MDB_GP_DIST, it, rc)
  CALL cmdb_REG('gp_number@hdr','MDB_GP_NUMBER', MDB_GP_NUMBER, it, rc)
  CALL cmdb_REG('grid_point_id@smos','MDB_GRID_PT_ID_SMOS', MDB_GRID_PT_ID_SMOS, it, rc)
  CALL cmdb_REG('hdr_count@poolmask', 'MDB_hdr_count_AT_poolmask', MDB_HDR_COUNT_AT_POOLMASK, it, rc)
!*AF removed this column  CALL cmdb_REG('ident@hdr', 'MDB_ident_AT_hdr', MDB_IDENT_AT_HDR, it, rc)
  CALL cmdb_REG('ident@radar_station', 'MDB_ident_AT_radar_station', MDB_IDENT_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('incidence@scatt_body', 'MDBSCBIA', MDBSCBIA, it, rc)
  CALL cmdb_REG('incidence_angle@smos','MDB_TB_ANG_SMOS',MDB_TB_ANG_SMOS,it,rc)
  CALL cmdb_REG('info@smos','MDB_INFO_SMOS',MDB_INFO_SMOS,it,rc)
  CALL cmdb_REG('inidate@desc', 'MDB_inidate_AT_desc', MDB_INIDATE_AT_DESC, it, rc)
  CALL cmdb_REG('initime@desc', 'MDB_initime_AT_desc', MDB_INITIME_AT_DESC, it, rc)
  CALL cmdb_REG('instdata@satob', 'MDBSBIUP', MDBSBIUP, it, rc)
  CALL cmdb_REG('instrument_type@resat', 'MDBRESATIT', MDBRESATIT, it, rc)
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
  CALL cmdb_REG('lat_fovcorner_1@resat', 'MDBRESATLA1', MDBRESATLA1, it, rc)
  CALL cmdb_REG('lat_fovcorner_2@resat', 'MDBRESATLA2', MDBRESATLA2, it, rc)
  CALL cmdb_REG('lat_fovcorner_3@resat', 'MDBRESATLA3', MDBRESATLA3, it, rc)
  CALL cmdb_REG('lat_fovcorner_4@resat', 'MDBRESATLA4', MDBRESATLA4, it, rc)
  CALL cmdb_REG('level@conv_body', 'MDB_LEVEL_AT_CONV_BODY', MDB_LEVEL_AT_CONV_BODY, it, rc)
  CALL cmdb_REG('likelihood@scatt_body', 'MDB_LIKELIHOOD_AT_SCATT_BODY', MDB_LIKELIHOOD_AT_SCATT_BODY, it, rc)
  CALL cmdb_REG('lon@hdr', 'MDBLON', MDBLON, it, rc)
  CALL cmdb_REG('lon@radar_station', 'MDB_lon_AT_radar_station', MDB_LON_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('lon_fovcorner_1@resat', 'MDBRESATLO1', MDBRESATLO1, it, rc)
  CALL cmdb_REG('lon_fovcorner_2@resat', 'MDBRESATLO2', MDBRESATLO2, it, rc)
  CALL cmdb_REG('lon_fovcorner_3@resat', 'MDBRESATLO3', MDBRESATLO3, it, rc)
  CALL cmdb_REG('lon_fovcorner_4@resat', 'MDBRESATLO4', MDBRESATLO4, it, rc)
  CALL cmdb_REG('lsm@modsurf', 'MDB_LSM', MDB_LSM, it, rc)
  CALL cmdb_REG('lsm@surfbody_feedback', 'MDB_LSM', MDB_LSM, it, rc)
  CALL cmdb_REG('seaice@modsurf', 'MDB_SEAICE', MDB_SEAICE, it, rc)
  CALL cmdb_REG('mapomm@index', 'MDB_mapomm_AT_index', MDB_MAPOMM_AT_INDEX, it, rc)
  CALL cmdb_REG('maptovscv@index', 'MDB_maptovscv_AT_index', MDB_MAPTOVSCV_AT_INDEX, it, rc)
  CALL cmdb_REG('max_bodylen@poolmask', 'MDB_max_bodylen_AT_poolmask', MDB_MAX_BODYLEN_AT_POOLMASK, it, rc)
  CALL cmdb_REG('max_fcdiag@fcdiagnostic', 'MDB_max_fcdiag_AT_fcdiag', MDB_MAX_FCDIAG_AT_FCDIAG, it, rc)
  CALL cmdb_REG('methane_correction@resat', 'MDB_CH4COR_AT_RESAT', MDB_CH4COR_AT_RESAT, it, rc)
  CALL cmdb_REG('mf_log_p@body', 'MDBRBPIO', MDBRBPIO, it, rc)
  CALL cmdb_REG('mf_stddev@body', 'MDBRBOE', MDBRBOE, it, rc)
  CALL cmdb_REG('mf_vertco_type@body', 'MDBRBVC', MDBRBVC, it, rc)
  CALL cmdb_REG('modby@desc', 'MDB_modby_AT_desc', MDB_MODBY_AT_DESC, it, rc)
  CALL cmdb_REG('moddate@desc', 'MDB_moddate_AT_desc', MDB_MODDATE_AT_DESC, it, rc)
  CALL cmdb_REG('modtime@desc', 'MDB_modtime_AT_desc', MDB_MODTIME_AT_DESC, it, rc)
  CALL cmdb_REG('model_timestep@timeslot_index', 'MDB_modstep_AT_timeslot_index', MDB_MODSTEP_AT_TIMESLOT_INDEX, it, rc)
  CALL cmdb_REG('mpc@scatt_body', 'MDB_mpc_AT_scatt_body', MDB_MPC_AT_SCATT_BODY, it, rc)

  CALL cmdb_REG('emis_atlas@radiance_body','MDB_emis_atlas',MDB_EMIS_ATLAS,it,rc)
  CALL cmdb_REG('emis_atlas_error@radiance_body','MDB_emis_atlas_error',MDB_EMIS_ATLAS_ERROR,it,rc)
  CALL cmdb_REG('emis_retr@radiance_body','MDB_emis_retr',MDB_EMIS_RETR,it,rc)
  CALL cmdb_REG('emis_fg@radiance_body','MDB_emis_fg',MDB_EMIS_FG,it,rc)
  CALL cmdb_REG('emis_rtin@radiance_body','MDB_emis_rtin',MDB_EMIS_RTIN,it,rc)
  CALL cmdb_REG('skintemp_retr@radiance_body','MDB_skintemp_retr',MDB_SKINTEMP_RETR,it,rc)
  CALL cmdb_REG('zenith_by_channel@radiance_body','MDB_ZENITH_BY_CHANNEL',MDB_ZENITH_BY_CHANNEL,it,rc)
  CALL cmdb_REG('tsfc@modsurf','MDB_tsfc',MDB_TSFC,it,rc)

  CALL cmdb_REG('mxup_traj@desc','MDB_mxup_traj_AT_desc', MDB_MXUP_TRAJ_AT_DESC, it, rc)
  CALL cmdb_REG('numtsl@desc','MDB_numtsl_AT_desc', MDB_NUMTSL_AT_DESC, it, rc)
  CALL cmdb_REG('nensemble@ensemble', 'MDB_nensemble_AT_ensemble', MDB_NENSEMBLE_AT_ENSEMBLE, it, rc)
  CALL cmdb_REG('nak@resat_averaging_kernel', 'MDB_nak_AT_resat_ak', MDB_NAK_AT_RESAT_AK, it, rc)
  CALL cmdb_REG('nlayer@body', 'MDB_nlayer_AT_body', MDB_NLAYER_AT_BODY, it, rc)
  CALL cmdb_REG('nretr_amb@scatt', 'MDB_nretr_amb', MDB_NRETR_AMB, it, rc)
  CALL cmdb_REG('ntan@limb', 'MDB_ntan_AT_limb', MDB_NTAN_AT_LIMB, it, rc)
  CALL cmdb_REG('number_layers@resat', 'MDBRESATNL', MDBRESATNL, it, rc)
  CALL cmdb_REG('nobs_averaged@radiance_body', 'MDB_nobs_averaged', MDB_NOBS_AVERAGED, it, rc)
  CALL cmdb_REG('stdev_averaged@radiance_body', 'MDB_stdev_averaged', MDB_STDEV_AVERAGED, it, rc)
  CALL cmdb_REG('nobs_averaged@smos', 'MDB_nobs_averaged', MDB_NOBS_AVERAGED, it, rc)
  CALL cmdb_REG('stdev_averaged@smos', 'MDB_stdev_averaged', MDB_STDEV_AVERAGED, it, rc)
  CALL cmdb_REG('numlev@hdr', 'MDB_numlev_AT_hdr', MDB_NUMLEV_AT_HDR, it, rc)
  CALL cmdb_REG('numactiveb@hdr', 'MDB_numactiveb_AT_hdr', MDB_NUMACTIVEB_AT_HDR, it, rc)
  CALL cmdb_REG('obs_ak_error@errstat', 'MDB_OBS_AK_ERROR_AT_ERRSTAT', MDB_OBS_AK_ERROR_AT_ERRSTAT, it, rc)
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

  CALL cmdb_REG('obs_dndz@gnssro_body', 'MDB_OBS_DNDZ_AT_ROBODY', MDB_OBS_DNDZ_AT_ROBODY, it, rc)
  CALL cmdb_REG('obs_refractivity@gnssro_body', 'MDB_OBS_REFRACTIVITY_AT_ROBODY', MDB_OBS_REFRACTIVITY_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_dndz@gnssro_body', 'MDB_BG_DNDZ_AT_ROBODY', MDB_BG_DNDZ_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_refractivity@gnssro_body', 'MDB_BG_REFRACTIVITY_AT_ROBODY', MDB_BG_REFRACTIVITY_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_layerno@gnssro_body', 'MDB_BG_LAYERNO_AT_ROBODY', MDB_BG_LAYERNO_AT_ROBODY, it, rc)
  CALL cmdb_REG('obs_tvalue@gnssro_body', 'MDB_OBS_TVALUE_AT_ROBODY', MDB_OBS_TVALUE_AT_ROBODY, it, rc)
  CALL cmdb_REG('obs_zvalue@gnssro_body', 'MDB_OBS_ZVALUE_AT_ROBODY', MDB_OBS_ZVALUE_AT_ROBODY, it, rc)
  CALL cmdb_REG('bg_tvalue@gnssro_body', 'MDB_BG_TVALUE_AT_ROBODY', MDB_BG_TVALUE_AT_ROBODY, it, rc)

  CALL cmdb_REG('tbvalue@allsky_body', 'MDB_tbvalue', MDB_TBVALUE, it, rc)
  CALL cmdb_REG('tbvaluetl@allsky_body', 'MDB_tbvaluetl', MDB_TBVALUETL, it, rc)
  CALL cmdb_REG('tbvaluead@allsky_body', 'MDB_tbvaluead', MDB_TBVALUEAD, it, rc)
  CALL cmdb_REG('datum_tbflag@allsky_body', 'MDB_DATUM_TBFLAG', MDB_DATUM_TBFLAG, it, rc)
  CALL cmdb_REG('orbit@radiance', 'MDB_ORBIT_AT_RADIANCE', MDB_ORBIT_AT_RADIANCE, it, rc)
  CALL cmdb_REG('pers_error@errstat', 'MDBPER', MDBPER, it, rc)
  CALL cmdb_REG('pixel_rot_angle@smos','MDB_TB_GEO_SMOS',MDB_TB_GEO_SMOS,it,rc)
  CALL cmdb_REG('polarisation@ssmi_body', 'MDBSSANP', MDBSSANP, it, rc)
  CALL cmdb_REG('polarisation@radar_body', 'MDB_polarisation_AT_radar_body', MDB_POLARISATION_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('polarisation@smos', 'MDB_polarisation_AT_smos', MDB_POLARISATION_AT_SMOS, it, rc)
  CALL cmdb_REG('poolno@poolmask', 'MDB_poolno_AT_poolmask', MDB_POOLNO_AT_POOLMASK, it, rc)
  CALL cmdb_REG('ppcode@conv_body', 'MDB_PPCODE_AT_CONV_BODY', MDB_PPCODE_AT_CONV_BODY, it, rc)
  CALL cmdb_REG('datum_qcflag@conv_body', 'MDB_DATUM_QCFLAG_AT_CONV_BODY', MDB_DATUM_QCFLAG_AT_CONV_BODY, it, rc)

  CALL cmdb_REG('vertco_reference_1@body', 'MDBPPP', MDBPPP, it, rc)
  CALL cmdb_REG('press@radar_body', 'MDB_press_AT_radar_body', MDB_PRESS_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('press@ssmi_body', 'MDB1DVPS', MDB1DVPS, it, rc)
  CALL cmdb_REG('vertco_reference_2@body', 'MDBPRL', MDBPRL, it, rc)
  CALL cmdb_REG('procid@index', 'MDB_procid_AT_index', MDB_PROCID_AT_INDEX, it, rc)
  CALL cmdb_REG('prodflag@scatt', 'MDBSCPFL', MDBSCPFL, it, rc)
  CALL cmdb_REG('product_type@resat', 'MDBRESATPT', MDBRESATPT, it, rc)
  CALL cmdb_REG('provider_qc@collocated_imager_information', 'MDB_provider_qc',MDB_PROVIDER_QC, it, rc)
  CALL cmdb_REG('q_1@ssmi_body', 'MDB1DVBQ', MDB1DVBQ, it, rc)
  CALL cmdb_REG('q_2@ssmi_body', 'MDB1DVAQ', MDB1DVAQ, it, rc)
  CALL cmdb_REG('q_1@radar_body', 'MDB_q1_AT_radar_body', MDB_Q1_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('q_2@radar_body', 'MDB_q2_AT_radar_body', MDB_Q2_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('q_1dv@radar_body', 'MDB_q_1dv_AT_radar_body', MDB_Q_1DV_AT_RADAR_BODY, it, rc)

  CALL cmdb_REG('qi_fc@satob', 'MDB_QI_FC_AT_SATOB', MDB_QI_FC_AT_SATOB, it, rc)
  CALL cmdb_REG('rff@satob', 'MDB_RFF_AT_SATOB', MDB_RFF_AT_SATOB, it, rc)
  CALL cmdb_REG('qi_nofc@satob', 'MDB_QI_NOFC_AT_SATOB', MDB_QI_NOFC_AT_SATOB, it, rc)
  CALL cmdb_REG('ee@satob', 'MDB_EE_AT_SATOB', MDB_EE_AT_SATOB, it, rc)
  CALL cmdb_REG('snow_depth@modsurf', 'MDB_SNOW_DEPTH', MDB_SNOW_DEPTH, it, rc)
  CALL cmdb_REG('snow_depth@surfbody_feedback', 'MDB_SNOW_DEPTH', MDB_SNOW_DEPTH, it, rc)
  CALL cmdb_REG('snow_density@surfbody_feedback', 'MDB_SNOW_DENSITY', MDB_SNOW_DENSITY, it, rc)
  CALL cmdb_REG('tb@satob', 'MDB_TB_AT_SATOB', MDB_TB_AT_SATOB, it, rc)
  CALL cmdb_REG('t@satob', 'MDB_T_AT_SATOB', MDB_T_AT_SATOB, it, rc)
  CALL cmdb_REG('h_assignment_error_u@satob','MDB_H_ASSIGNMENT_ERROR_U_AT_SATOB', &
              & MDB_H_ASSIGNMENT_ERROR_U_AT_SATOB,it,rc)
  CALL cmdb_REG('h_assignment_error_v@satob','MDB_H_ASSIGNMENT_ERROR_V_AT_SATOB', &
              & MDB_H_ASSIGNMENT_ERROR_V_AT_SATOB,it,rc)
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
  CALL cmdb_REG('quality_retrieval@resat', 'MDBRESATQR', MDBRESATQR, it, rc)
  CALL cmdb_REG('rank_cld@radiance_body', 'MDB_rank_cld', MDB_RANK_CLD, it, rc)
  CALL cmdb_REG('jacobian_peak@body', 'MDB_JACOBIAN_PEAK', MDB_JACOBIAN_PEAK, it, rc)
  CALL cmdb_REG('jacobian_peakl@body', 'MDB_JACOBIAN_PEAKL', MDB_JACOBIAN_PEAKL, it, rc)
  CALL cmdb_REG('jacobian_hpeak@body', 'MDB_JACOBIAN_HPEAK', MDB_JACOBIAN_HPEAK, it, rc)
  CALL cmdb_REG('jacobian_hpeakl@body', 'MDB_JACOBIAN_HPEAKL', MDB_JACOBIAN_HPEAKL, it, rc)
  CALL cmdb_REG('radcost@ssmi_body', 'MDBS1DVC', MDBS1DVC, it, rc)
  CALL cmdb_REG('radcurv@gnssro', 'MDB_RADCURV', MDB_RADCURV, it, rc)
  CALL cmdb_REG('reflcost@radar_body', 'MDB_reflcost_AT_radar_body', MDB_REFLCOST_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('rad_4dan@ssmi_body','MDB_rad_4dan_AT_ssmi_body',MDB_RAD_4DAN_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_acc_pure@smos','MDB_RAD_ACC_PURE_SMOS',MDB_RAD_ACC_PURE_SMOS,it,rc)
  CALL cmdb_REG('rad_acc_cross@smos','MDB_RAD_ACC_CROS_SMOS',MDB_RAD_ACC_CROS_SMOS,it,rc)
  CALL cmdb_REG('rad_an_depar@ssmi_body','MDB_rad_an_depar_AT_ssmi_body',MDB_RAD_AN_DEPAR_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_bias@ssmi_body','MDB_rad_bias_AT_ssmi_body',MDB_RAD_BIAS_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_fg_3d@ssmi_body','MDB_rad_fg_3d_AT_ssmi_body',MDB_RAD_FG_3D_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_fg_depar@ssmi_body','MDB_rad_fg_depar_AT_ssmi_body',MDB_RAD_FG_DEPAR_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_obs@ssmi_body','MDB_rad_obs_AT_ssmi_body',MDB_RAD_OBS_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('rad_obs_err@ssmi_body','MDB_rad_obs_err_AT_ssmi_body',MDB_RAD_OBS_ERR_AT_SSMI_BODY,it,rc)
  CALL cmdb_REG('datum_rdbflag@body', 'MDBRDFL', MDBRDFL, it, rc)
  CALL cmdb_REG('reportno@hdr', 'MDB_reportno_AT_hdr', MDB_REPORTNO_AT_HDR, it, rc)
  CALL cmdb_REG('report_rdbflag@hdr', 'MDBRFL', MDBRFL, it, rc)
  CALL cmdb_REG('report_tbflag@smos','MDB_TB_FLAG_SMOS',MDB_TB_FLAG_SMOS,it,rc)
  CALL cmdb_REG('repres_error@errstat', 'MDBRER', MDBRER, it, rc)
  CALL cmdb_REG('retrsource@resat', 'MDB_retrsource_AT_resat', MDB_RETRSOURCE_AT_RESAT, it, rc)
  CALL cmdb_REG('satellite_instrument@sat', 'MDB_SATINST_AT_sat', MDB_SATINST_AT_SAT, it, rc)
  CALL cmdb_REG('satellite_identifier@sat', 'MDB_satid_AT_sat', MDB_SATID_AT_SAT, it, rc)
  CALL cmdb_REG('gen_centre@sat', 'MDB_gen_centre_AT_sat', MDB_GEN_CENTRE_AT_SAT, it, rc)
  CALL cmdb_REG('gen_subcentre@sat', 'MDB_gen_subcentre_AT_sat', MDB_GEN_SUBCENTRE_AT_SAT, it, rc)
  CALL cmdb_REG('datastream@sat', 'MDB_datastream_AT_sat', MDB_DATASTREAM_AT_SAT, it, rc)
  CALL cmdb_REG('scanline@radiance', 'MDB_SCANLINE_AT_RADIANCE', MDB_SCANLINE_AT_RADIANCE, it, rc)
  CALL cmdb_REG('scanpos@radiance', 'MDB_SCANPOS_AT_RADIANCE', MDB_SCANPOS_AT_RADIANCE, it, rc)
  CALL cmdb_REG('skintemper@radiance', 'MDB_SKINTEMPER_AT_RADIANCE', MDB_SKINTEMPER_AT_RADIANCE, it, rc)
  CALL cmdb_REG('scatterindex_89_157@radiance', 'MDB_SCATTERINDEX_89_157', MDB_SCATTERINDEX_89_157, it, rc)
  CALL cmdb_REG('scatterindex_23_89@radiance', 'MDB_SCATTERINDEX_23_89', MDB_SCATTERINDEX_23_89, it, rc)
  CALL cmdb_REG('scatterindex_23_165@radiance', 'MDB_SCATTERINDEX_23_165', MDB_SCATTERINDEX_23_165, it, rc)
  CALL cmdb_REG('lwp_obs@radiance', 'MDB_LWP_OBS', MDB_LWP_OBS, it, rc)
  CALL cmdb_REG('segment_size_x@satob', 'MDB_segment_size_x_AT_satob', MDB_SEGMENT_SIZE_X_AT_SATOB, it, rc)
  CALL cmdb_REG('segment_size_y@satob', 'MDB_segment_size_y_AT_satob', MDB_SEGMENT_SIZE_Y_AT_SATOB, it, rc)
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
  CALL cmdb_REG('snapshot_acc@smos', 'MDB_snapshot_acc_smos', MDB_SNAPSHOT_ACC_SMOS, it, rc)
  CALL cmdb_REG('snapshot_id@smos', 'MDB_snapshot_id_smos', MDB_SNAPSHOT_ID_SMOS, it, rc)
  CALL cmdb_REG('snapshot_quality@smos', 'MDB_SNAPSHOT_QLT_SMOS', MDB_SNAPSHOT_QLT_SMOS, it, rc)
  CALL cmdb_REG('snow_ice_indicator@resat', 'MDBAERSII', MDBAERSII, it, rc)
  CALL cmdb_REG('soilmoist_sd@scatt_body', 'MDBSCSMS', MDBSCSMS, it, rc)
  CALL cmdb_REG('soilmoist_cf@scatt_body', 'MDBSCSMC', MDBSCSMC, it, rc)
  CALL cmdb_REG('soilmoist_pf@scatt_body', 'MDBSCSMP', MDBSCSMP, it, rc)
  CALL cmdb_REG('solar_azimuth@sat', 'MDB_solar_azimuth_AT_sat', MDB_SOLAR_AZIMUTH_AT_SAT, it, rc)
  CALL cmdb_REG('solar_zenith@sat', 'MDB_solar_zenith_AT_sat', MDB_SOLAR_ZENITH_AT_SAT, it, rc)
  CALL cmdb_REG('solar_elevation@resat', 'MDBRESATSOE', MDBRESATSOE, it, rc)
  CALL cmdb_REG('sonde_type@conv', 'MDB_sonde_type_AT_conv', MDB_SONDE_TYPE_AT_CONV, it, rc)
  CALL cmdb_REG('flight_phase@conv', 'MDB_FLIGHT_PHASE_AT_CONV', MDB_FLIGHT_PHASE_AT_CONV, it, rc)
  CALL cmdb_REG('flight_dp_o_dt@conv', 'MDB_FLIGHT_DP_O_DT_AT_CONV', MDB_FLIGHT_DP_O_DT_AT_CONV, it, rc)
  CALL cmdb_REG('sortbox@hdr', 'MDBBOX', MDBBOX, it, rc)
  CALL cmdb_REG('source@hdr', 'MDB_source_AT_hdr', MDB_SOURCE_AT_HDR, it, rc)
  CALL cmdb_REG('stalt@hdr', 'MDBALT', MDBALT, it, rc)
  CALL cmdb_REG('stalt@radar_station', 'MDB_stalt_AT_radar_station', MDB_STALT_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('statid@hdr', 'MDBSID', MDBSID, it, rc)
  CALL cmdb_REG('station_type@conv', 'MDB_station_type_AT_conv', MDB_STATION_TYPE_AT_CONV, it, rc)
  CALL cmdb_REG('datum_status@body', 'MDBDSTA', MDBDSTA, it, rc)
  CALL cmdb_REG('datum_status@surfbody_feedback', 'MDBDSTA', MDBDSTA, it, rc)
  CALL cmdb_REG('report_status@hdr', 'MDBRST', MDBRST, it, rc)
  CALL cmdb_REG('subseqno@hdr', 'MDB_subseqno_AT_hdr', MDB_SUBSEQNO_AT_HDR, it, rc)
  CALL cmdb_REG('subsetno@hdr', 'MDB_subsetno_AT_hdr', MDB_SUBSETNO_AT_HDR, it, rc)
  CALL cmdb_REG('subtype@hdr', 'MDB_subtype_AT_hdr', MDB_SUBTYPE_AT_HDR, it, rc)
  CALL cmdb_REG('sun_bt@smos', 'MDB_SUN_BT_SMOS', MDB_SUN_BT_SMOS, it, rc)
  CALL cmdb_REG('subtype@poolmask', 'MDB_subtype_AT_poolmask', MDB_SUBTYPE_AT_POOLMASK, it, rc)
  CALL cmdb_REG('surface_class@modsurf', 'MDB_SURFACE_CLASS', MDB_SURFACE_CLASS, it, rc)
  CALL cmdb_REG('surface_height@resat', 'MDB_sfc_height_AT_RESAT', MDB_sfc_height_AT_RESAT, it, rc)
  CALL cmdb_REG('surface_type_indicator@resat', 'MDBAERSTF', MDBAERSTF, it, rc)
  CALL cmdb_REG('surfpress_1@ssmi', 'MDB1BPS', MDB1BPS, it, rc)
  CALL cmdb_REG('tbcorr@body', 'MDB_tbcorr_AT_body', MDB_TBCORR_AT_BODY, it, rc)
  CALL cmdb_REG('target@index', 'MDB_target_AT_index', MDB_TARGET_AT_INDEX, it, rc)
  CALL cmdb_REG('tausfc@radiance_body', 'MDB_tausfc', MDB_TAUSFC, it, rc)
  CALL cmdb_REG('report_tbflag@smos','MDB_TB_FLAG_SMOS',MDB_TB_FLAG_SMOS,it,rc)
  CALL cmdb_REG('tcwv_fg@ssmi_body','MDB1BPWS',MDB1BPWS,it,rc)
  CALL cmdb_REG('tcwv_fg_err@ssmi_body','MDB1DREP',MDB1DREP,it,rc)
  CALL cmdb_REG('tbvalue@smos','MDB_TB_SMOS',MDB_TB_SMOS, it, rc)
  CALL cmdb_REG('temp_1@ssmi_body', 'MDB1DVBT', MDB1DVBT, it, rc)
  CALL cmdb_REG('temp_2@ssmi_body', 'MDB1DVAT', MDB1DVAT, it, rc)
  CALL cmdb_REG('temp_1@radar_body', 'MDB_temp1_AT_radar_body', MDB_TEMP1_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('temp_2@radar_body', 'MDB_temp2_AT_radar_body', MDB_TEMP2_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('temp_1dv@radar_body', 'MDB_temp_1dv_AT_radar_body', MDB_TEMP_1DV_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('time@hdr', 'MDBETM', MDBETM, it, rc)
  CALL cmdb_REG('time@radar_body', 'MDB_time_AT_radar_body', MDB_TIME_AT_RADAR_BODY, it, rc)
  CALL cmdb_REG('topo_complex@scatt_body', 'MDBSCSMT', MDBSCSMT, it, rc)
  CALL cmdb_REG('trlat@hdr', 'MDBTLA', MDBTLA, it, rc)
  CALL cmdb_REG('trlon@hdr', 'MDBTLO', MDBTLO, it, rc)
  CALL cmdb_REG('timeslot@index', 'MDB_tslot_AT_index', MDB_TSLOT_AT_INDEX, it, rc)
  CALL cmdb_REG('timeslot@poolmask', 'MDB_tslot_AT_poolmask', MDB_TSLOT_AT_POOLMASK, it, rc)
  CALL cmdb_REG('thinningtimekey@hdr', 'MDB_thinningtimekey_AT_hdr', MDB_THINNINGTIMEKEY_AT_HDR, it, rc)
  CALL cmdb_REG('timeslot@timeslot_index', 'MDB_timeslot_AT_timeslot_index', MDB_TIMESLOT_AT_TIMESLOT_INDEX, it, rc)
  CALL cmdb_REG('timeseries_index@conv', 'MDB_tsix_AT_conv', MDB_TSIX_AT_CONV, it, rc)
  CALL cmdb_REG('tracking_error_u@satob','MDB_TRACKING_ERROR_U_AT_SATOB',MDB_TRACKING_ERROR_U_AT_SATOB,it,rc)
  CALL cmdb_REG('tracking_error_v@satob','MDB_TRACKING_ERROR_V_AT_SATOB',MDB_TRACKING_ERROR_V_AT_SATOB,it,rc)
  CALL cmdb_REG('type@radar_station', 'MDB_type_AT_radar_station', MDB_TYPE_AT_RADAR_STATION, it, rc)
  CALL cmdb_REG('typesurf@radiance', 'MDB_TYPESURF_AT_RADIANCE', MDB_TYPESURF_AT_RADIANCE, it, rc)
  CALL cmdb_REG('unique_identifier@conv', 'MDB_uid_AT_conv', MDB_UID_AT_CONV, it, rc)
  CALL cmdb_REG('undulation@gnssro', 'MDB_UNDULATION', MDB_UNDULATION, it, rc)
  CALL cmdb_REG('varno@body', 'MDBVNM', MDBVNM, it, rc)
  CALL cmdb_REG('warm_nedt@radiance_body', 'MDB_warm_nedt_AT_radiance_body',MDB_WARM_NEDT_AT_RADIANCE_BODY, it, rc)
  CALL cmdb_REG('vertco_type@body', 'MDBVCO', MDBVCO, it, rc)
  CALL cmdb_REG('water_fraction@smos', 'MDB_WATER_FRAC_SMOS', MDB_WATER_FRAC_SMOS, it, rc)
  CALL cmdb_REG('wetland_fraction@scatt_body', 'MDBSCSMW', MDBSCSMW, it, rc)
  CALL cmdb_REG('windspeed10m@modsurf', 'MDB_WINDSPEED10M', MDB_WINDSPEED10M, it, rc)
  CALL cmdb_REG('u10m@modsurf', 'MDB_U10M', MDB_U10M, it, rc)
  CALL cmdb_REG('v10m@modsurf', 'MDB_V10M', MDB_V10M, it, rc)
  CALL cmdb_REG('window_offset@hdr', 'MDB_WINDOW_OFFSET', MDB_WINDOW_OFFSET, it, rc)
  CALL cmdb_REG('wvc_qf@scatt', 'MDB_wvc_qf', MDB_WVC_QF, it, rc)
  CALL cmdb_REG('zenith@sat','MDB_zenith_AT_sat',MDB_ZENITH_AT_SAT, it, rc)

!-----------------------------------------------
!-- New entries in ALPHABETICAL order, please !!
!-----------------------------------------------

  CALL cmdb_VECREG('LINK(radiance_body)@radiance', 'MLNK_radiance2radiance_body', &
                              &                 MLNK_RADIANCE2RADIANCE_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(conv)@hdr', 'MLNK_hdr2conv', MLNK_HDR2CONV, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(conv_body)@conv', 'MLNK_conv2conv_body', MLNK_CONV2CONV_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(gbrad)@hdr', 'MLNK_hdr2gbrad', MLNK_HDR2GBRAD, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(gbrad_body)@gbrad', 'MLNK_gbrad2gbrad_body', MLNK_GBRAD2GBRAD_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(raingg)@hdr', 'MLNK_hdr2raingg', MLNK_HDR2RAINGG, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(raingg_body)@raingg', 'MLNK_raingg2raingg_body', MLNK_RAINGG2RAINGG_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(allsky)@radiance', 'MLNK_radiance2allsky', MLNK_RADIANCE2ALLSKY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(allsky_body)@allsky', 'MLNK_allsky2allsky_body', MLNK_ALLSKY2ALLSKY_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(auxiliary)@hdr', 'MLNK_hdr2auxiliary', MLNK_HDR2AUXILIARY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(auxiliary_body)@auxiliary', 'MLNK_auxiliary2auxiliary_body', &
                 & MLNK_AUXILIARY2AUXILIARY_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(body)@hdr', 'MLNK_hdr2body', MLNK_HDR2BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(cloud_sink)@radiance', 'MLNK_radiance2cloud_sink', MLNK_RADIANCE2CLOUD_SINK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(ensemble)@hdr', 'MLNK_hdr2ensemble', MLNK_HDR2ENSEMBLE, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(errstat)@hdr', 'MLNK_hdr2errstat', MLNK_HDR2ERRSTAT, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(fcdiagnostic)@desc', 'MLNK_desc2fcdiag', MLNK_DESC2FCDIAG, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(gnssro)@sat', 'MLNK_sat2gnssro', MLNK_SAT2GNSSRO, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(gnssro_body)@gnssro', 'MLNK_gnssro2gnssro_body', MLNK_GNSSRO2GNSSRO_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(hdr)@desc', 'MLNK_desc2hdr', MLNK_DESC2HDR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(hdr)@index', 'MLNK_index2hdr', MLNK_INDEX2HDR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(collocated_imager_information)@radiance', 'MLNK_radiance2colloc_im_info', &
&                  MLNK_RADIANCE2COLLOC_IM_INFO, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(index)@timeslot_index', 'MLNK_timeslot_index2index', MLNK_TIMESLOT_INDEX2INDEX, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(limb)@sat', 'MLNK_sat2limb', MLNK_SAT2LIMB, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(modsurf)@hdr', 'MLNK_hdr2modsurf', MLNK_HDR2MODSURF, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(surfbody_feedback)@hdr', 'MLNK_hdr2surfbody_feedback', MLNK_HDR2SURFBODY_FEEDBACK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(poolmask)@desc', 'MLNK_desc2poolmask', MLNK_DESC2POOLMASK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radar_station)@sat', 'MLNK_sat2radar_station', MLNK_SAT2RADAR_STATION, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radar)@sat', 'MLNK_sat2radar', MLNK_SAT2RADAR, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radar_body)@radar', 'MLNK_radar2radar_body', MLNK_RADAR2RADAR_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(radiance)@sat', 'MLNK_sat2radiance', MLNK_SAT2RADIANCE, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(resat)@sat', 'MLNK_sat2resat', MLNK_SAT2RESAT, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(sat)@hdr', 'MLNK_hdr2sat', MLNK_HDR2SAT, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(satob)@sat', 'MLNK_sat2satob', MLNK_SAT2SATOB, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(scatt)@sat', 'MLNK_sat2scatt', MLNK_SAT2SCATT, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(scatt_body)@scatt', 'MLNK_scatt2scatt_body', MLNK_SCATT2SCATT_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(cloud_sink)@radiance', 'MLNK_radiance2cloud_sink', MLNK_RADIANCE2CLOUD_SINK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(smos)@sat', 'MLNK_sat2smos', MLNK_SAT2SMOS, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(ssmi)@sat', 'MLNK_sat2ssmi', MLNK_SAT2SSMI, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(ssmi_body)@ssmi', 'MLNK_ssmi2ssmi_body', MLNK_SSMI2SSMI_BODY, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(resat_averaging_kernel)@resat', 'MLNK_resat2resat_ak', MLNK_RESAT2RESAT_AK, 1, 2, it, rc)
  CALL cmdb_VECREG('LINK(timeslot_index)@desc', 'MLNK_desc2timeslot_index', MLNK_DESC2TIMESLOT_INDEX, 1, 2, it, rc)
  CALL cmdb_VECREG('apak@resat_averaging_kernel','MDB_apak_AT_resat_ak',MDB_APAK_AT_RESAT_AK,1,JPMX_AK,it,rc)
  CALL cmdb_VECREG('cloud_index@limb','MDB_cloud_index_AT_limb',MDB_CLOUD_INDEX_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)
  CALL cmdb_VECREG('ctop@cloud_sink', 'MDB_ctop_AT_cloud_sink', MDB_CTOP_AT_CLOUD_SINK, 1, KNMXUPD, it, rc)
  CALL cmdb_VECREG('camt@cloud_sink', 'MDB_camt_AT_cloud_sink', MDB_CAMT_AT_CLOUD_SINK, 1, KNMXUPD, it, rc)
  CALL cmdb_VECREG('duplseqno@hdr', 'MDB_duplseqno_AT_hdr', MDB_DUPLSEQNO_AT_HDR, 1, JP_MAXDUPL, it, rc)
  CALL cmdb_VECREG('obs_corr_ev@errstat','MDB_obscorev_AT_errstat', MDB_OBSCOREV_AT_ERRSTAT, 1, JP_NUMEV, it, rc)
  CALL cmdb_VECREG('obs_corr_diag@errstat', 'MDB_obscordiag_AT_errstat', MDB_OBSCORDIAG_AT_ERRSTAT, 1, JP_NUMDIAG, it, rc)
  CALL cmdb_VECREG('iwp@ssmi','MDB1D_IWP',MDB1D_IWP,1,4,it,rc)
  CALL cmdb_VECREG('cwp@ssmi','MDB1D_CWP',MDB1D_CWP,1,4,it,rc)
  CALL cmdb_VECREG('pak@resat_averaging_kernel','MDB_pak_AT_resat_ak',MDB_PAK_AT_RESAT_AK,1,JPMX_AK,it,rc)
  CALL cmdb_VECREG('prec_cv@ssmi','MDB_prec_cv_AT_ssmi',MDB_PREC_CV_AT_SSMI,1,2,it,rc)
  CALL cmdb_VECREG('prec_st@ssmi','MDB_prec_st_AT_ssmi',MDB_PREC_ST_AT_SSMI,1,2,it,rc)
  CALL cmdb_VECREG('ptan@limb','MDB_ptan_AT_limb',MDB_PTAN_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)
  CALL cmdb_VECREG('qmod@radar','MDB_qmod_AT_radar',MDB_QMOD_AT_RADAR,1,JPMX_RADAR_NIV,it,rc)
  CALL cmdb_VECREG('rain@ssmi_body','MDB_rain_AT_ssmi_body',MDB_RAIN_AT_SSMI_BODY,1,2,it,rc)
  CALL cmdb_VECREG('rwp@ssmi','MDB1D_RWP',MDB1D_RWP,1,4,it,rc)
  CALL cmdb_VECREG('report_aux@auxiliary', 'MDB_aux_AT_auxiliary', MDB_AUX_AT_AUXILIARY, 1, JP_NUMAUX, it, rc)
  CALL cmdb_VECREG('datum_aux@auxiliary_body', 'MDB_aux_AT_auxiliary_body', &
                 & MDB_AUX_AT_AUXILIARY_BODY, 1, JP_NUMAUX, it, rc)
  CALL cmdb_VECREG('skintemp@radiance', 'MDB_SKINTEMP_AT_RADIANCE', MDB_SKINTEMP_AT_RADIANCE, 1, KNMXUPD+1, it, rc)
  CALL cmdb_VECREG('snow@ssmi_body','MDB_snow_AT_ssmi_body',MDB_SNOW_AT_SSMI_BODY,1,2,it,rc)
  CALL cmdb_VECREG('swp@ssmi','MDB1D_SWP',MDB1D_SWP,1,4,it,rc)
  CALL cmdb_VECREG('thinningkey@hdr','MDB_thinningkey_AT_hdr',MDB_THINNINGKEY_AT_HDR,1,JP_NUMTHBOX, it, rc)
  CALL cmdb_VECREG('thtan@limb','MDB_thtan_AT_limb',MDB_THTAN_AT_LIMB,1,JPMX_LIMB_TAN,it,rc)
  CALL cmdb_VECREG('u10m@ssmi', 'MDB1BSUS', MDB1BSUS, 1, 2, it, rc)
  CALL cmdb_VECREG('v10m@ssmi', 'MDB1BSVS', MDB1BSVS, 1, 2, it, rc)
  CALL cmdb_VECREG('wak@resat_averaging_kernel','MDB_wak_AT_resat_ak',MDB_WAK_AT_RESAT_AK,1,JPMX_AK,it,rc)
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

    CALL append_num(CLvarname, 'hires@update_', jup)
    CALL append_num(CLmdbname, 'MDBIFC1(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDBIFC1(jup), it, rc)

    CALL append_num(CLvarname, 'datum_tbflag_hires@update_', jup)
    CALL append_num(CLmdbname, 'MDB_DATUM_TBFLAG_HIRES(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_DATUM_TBFLAG_HIRES(jup), it, rc)

    CALL append_num(CLvarname, 'datum_status_hires@update_', jup)
    CALL append_num(CLmdbname, 'MDB_DATUM_STATUS_HIRES(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_DATUM_STATUS_HIRES(jup), it, rc)


    CALL append_num(CLvarname, 'lores@update_', jup)
    CALL append_num(CLmdbname, 'MDBIFC2(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDBIFC2(jup), it, rc)

    do jiter=1,3 ! Yannick - Note: hardcoded #3 ;-(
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
    CALL append_num(CLmdbname, 'MLNK_ensemble2enkf(1,', jup)
    clinfo1 = trim(CLvarname)//')@ensemble'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_ENSEMBLE2ENKF(1,jup), it, rc)

    CALL append_num(CLvarname, 'LINKLEN(enkf_', jup)
    CALL append_num(CLmdbname, 'MLNK_ensemble2enkf(2,', jup)
    clinfo1 = trim(CLvarname)//')@ensemble'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_ENSEMBLE2ENKF(2,jup), it, rc)

    CALL append_num(CLvarname, 'member@enkf_', jup)
    CALL append_num(CLmdbname, 'MDB_MEMBER_AT_ENKF(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_MEMBER_AT_ENKF(jup), it, rc)

    CALL append_num(CLvarname, 'hprior@enkf_', jup)
    CALL append_num(CLmdbname, 'MDB_HPRIOR_AT_ENKF(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_HPRIOR_AT_ENKF(jup), it, rc)

  end do 
! ENDA entries
  do jup=1, KNMXENDA
    CALL append_num(CLvarname, 'LINKOFFSET(enda_', jup)
    CALL append_num(CLmdbname, 'MLNK_ensemble2enda(1,', jup)
    clinfo1 = trim(CLvarname)//')@ensemble'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_ENSEMBLE2ENDA(1,jup), it, rc)

    CALL append_num(CLvarname, 'LINKLEN(enda_', jup)
    CALL append_num(CLmdbname, 'MLNK_ensemble2enda(2,', jup)
    clinfo1 = trim(CLvarname)//')@ensemble'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_ENSEMBLE2ENDA(2,jup), it, rc)

    CALL append_num(CLvarname, 'member@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_MEMBER_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_MEMBER_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'report_status@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_REPORT_STATUS_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_REPORT_STATUS_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'report_event1@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_REPORT_EVENT1_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_REPORT_EVENT1_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'obsvalue@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_OBSVALUE_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_OBSVALUE_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'datum_anflag@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_DATUM_ANFLAG_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_DATUM_ANFLAG_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'datum_status@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_DATUM_STATUS_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_DATUM_STATUS_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'datum_event1@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_DATUM_EVENT1_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_DATUM_EVENT1_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'biascorr@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_BIASCORR_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_BIASCORR_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'biascorr_fg@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_BIASCORR_FG_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_BIASCORR_FG_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'an_depar@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_AN_DEPAR_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_AN_DEPAR_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'fg_depar@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_FG_DEPAR_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_FG_DEPAR_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'qc_pge@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_QC_PGE_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_QC_PGE_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'final_obs_error@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_FINAL_OBS_ERROR_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_FINAL_OBS_ERROR_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'obs_error@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_OBS_ERROR_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_OBS_ERROR_AT_ENDA(jup), it, rc)

    CALL append_num(CLvarname, 'fg_error@enda_', jup)
    CALL append_num(CLmdbname, 'MDB_FG_ERROR_AT_ENDA(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_FG_ERROR_AT_ENDA(jup), it, rc)

!    do jiter=1,3 ! Note: hardcoded #2 i.e. number of update;-( otherwise it does not work...
    do jiter=1,KNMXUPD+1
      CALL append_num(CLvarname, 'skintemp_', jiter)
      CALL append_num(CLvarname, trim(CLvarname)//'@enda_', jup)
!     Will be mapped to MDB_SKINTEMP(jiter,jup); see ifs/common/yomdb_*.h -files
      CALL append_num(CLmdbname, 'MDB_SKINTEMP(',jiter)
      CALL append_num(CLmdbname, trim(CLmdbname)//',',jup)
!     The mapping :
      clinfo2 = trim(CLmdbname)//')'
      CALL cmdb_REG(CLvarname, clinfo2, MDB_SKINTEMP_AT_ENDA(jiter,jup), it, rc)
    enddo

  end do

! ENDA entries for surface analysis feedback
  do jup=1, KNMXENDA
    CALL append_num(CLvarname, 'LINKOFFSET(surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MLNK_ensemble2surfbody_feedback(1,', jup)
    clinfo1 = trim(CLvarname)//')@ensemble'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_ENSEMBLE2SURFBODY_FEEDBACK(1,jup), it, rc)

    CALL append_num(CLvarname, 'LINKLEN(surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MLNK_ensemble2surfbody_feedback(2,', jup)
    clinfo1 = trim(CLvarname)//')@ensemble'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_ENSEMBLE2SURFBODY_FEEDBACK(2,jup), it, rc)

    CALL append_num(CLvarname, 'fg_depar@surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MDB_FG_DEPAR_AT_SFC_FB(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_FG_DEPAR_AT_SFC_FB(jup), it, rc)

    CALL append_num(CLvarname, 'an_depar@surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MDB_AN_DEPAR_AT_SFC_FB(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_AN_DEPAR_AT_SFC_FB(jup), it, rc)

    CALL append_num(CLvarname, 'datum_sfc_event@surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MDB_DATUM_SFC_EVENT_AT_SFC_FB(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_DATUM_SFC_EVENT_AT_SFC_FB(jup), it, rc)

    CALL append_num(CLvarname, 'lsm@surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MDB_LSM_AT_SFC_FB(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_LSM_AT_SFC_FB(jup), it, rc)

    CALL append_num(CLvarname, 'snow_depth@surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MDB_SNOW_DEPTH_AT_SFC_FB(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_SNOW_DEPTH_AT_SFC_FB(jup), it, rc)

    CALL append_num(CLvarname, 'snow_density@surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MDB_SNOW_DENSITY_AT_SFC_FB(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_SNOW_DENSITY_AT_SFC_FB(jup), it, rc)


    CALL append_num(CLvarname, 'datum_status@surfbody_feedback_', jup)
    CALL append_num(CLmdbname, 'MDB_DATUM_STATUS_AT_SFC_FB(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_DATUM_STATUS_AT_SFC_FB(jup), it, rc)
  end do

! forecast diagnostic entries
  do jup=1, KNMXFCDIAG
    CALL append_num(CLvarname, 'LINKOFFSET(fcdiagnostic_body_', jup)
    CALL append_num(CLmdbname, 'MLNK_fcdiag2fcdiag_body(1,', jup)
    clinfo1 = trim(CLvarname)//')@fcdiagnostic'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_FCDIAG2FCDIAG_BODY(1,jup), it, rc)

    CALL append_num(CLvarname, 'LINKLEN(fcdiagnostic_body_', jup)
    CALL append_num(CLmdbname, 'MLNK_fcdiag2fcdiag_body(2,', jup)
    clinfo1 = trim(CLvarname)//')@fcdiagnostic'
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(clinfo1, clinfo2, MLNK_FCDIAG2FCDIAG_BODY(2,jup), it, rc)

    CALL append_num(CLvarname, 'fc_depar@fcdiagnostic_body_', jup)
    CALL append_num(CLmdbname, 'MDB_FC_DEPAR_AT_FCDIAG_BODY(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_FC_DEPAR_AT_FCDIAG_BODY(jup), it, rc)

    CALL append_num(CLvarname, 'fc_step@fcdiagnostic_body_', jup)
    CALL append_num(CLmdbname, 'MDB_FC_STEP_AT_FCDIAG_BODY(', jup)
    clinfo2 = trim(CLmdbname)//')'
    CALL cmdb_REG(CLvarname, clinfo2, MDB_FC_STEP_AT_FCDIAG_BODY(jup), it, rc)

  end do

  CALL unmapdb(it)
enddo ! do it = 1, inumt

IMXUPD_saved = KNMXUPD
IMXENKF_saved = KNMXENKF
IMXENDA_saved = KNMXENDA
LL_called = .TRUE.

if (ODBMP_myproc == 1) then
  CALL cmdb_debug(0, 'INITMDB: After registrations')
  CALL cODB_getenv('ODB_MDB_PRINT', env)
  if (env /= ' ') then
    call cmdb_print(6, 'INITMDB: After regs', 0, -1, rc)
  endif
endif

IF (LHOOK) CALL DR_HOOK('INITMDB',1,ZHOOK_HANDLE)

#include "inumtdef_undef.h"
#include "yomdb_defs_undef.h"

END SUBROUTINE INITMDB
