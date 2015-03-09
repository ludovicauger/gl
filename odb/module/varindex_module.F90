MODULE varindex_module
USE PARKIND1  ,ONLY : JPIM

  implicit none

!   hdr table
!   ---------
    INTEGER(KIND=JPIM), parameter :: hdrlen=26

    character(len=64) , dimension(hdrlen)  :: hdrname
    INTEGER(KIND=JPIM)           , dimension(hdrlen)      :: hdridx
    INTEGER(KIND=JPIM)                                    :: i_subtype, i_bufrtype
    INTEGER(KIND=JPIM)                                    :: i_date, i_time, i_statid
    INTEGER(KIND=JPIM)                                    :: i_rdbflag, i_lat, i_lon, i_numlev
    INTEGER(KIND=JPIM)                                    :: i_sat, i_body, i_conv, i_errstat
    INTEGER(KIND=JPIM)                                    :: i_seqno, i_subsetno
    INTEGER(KIND=JPIM)                                    :: i_retrtype, i_source
    INTEGER(KIND=JPIM)                                    :: i_distribtype
    INTEGER(KIND=JPIM)                                    :: i_groupid, i_reportype, i_obstype, i_codetype, i_sensor
    INTEGER(KIND=JPIM)                                    :: i_stalt
    INTEGER(KIND=JPIM)                                    :: i_instrument_type
    INTEGER(KIND=JPIM)                                    :: i_report_event1

!   body table
!   ----------

    INTEGER(KIND=JPIM), parameter :: bodylen=13

    character(len=64) , dimension(bodylen) :: bodyname
    INTEGER(KIND=JPIM)           , dimension(bodylen) :: bodyidx
    INTEGER(KIND=JPIM)                                :: j_varno, j_vertco_type
    INTEGER(KIND=JPIM)                                :: j_rdbflag, j_entryno
    INTEGER(KIND=JPIM)                                :: j_press,j_press_rl, j_obsvalue
    INTEGER(KIND=JPIM)                                :: j_nlayer, j_biascorr, j_tbcorr
    INTEGER(KIND=JPIM)                                :: j_wdeff_bcorr
    INTEGER(KIND=JPIM)                                :: j_an_depar, j_fg_depar

!   errstat table
!   -------------

    INTEGER(KIND=JPIM), parameter                       :: errstatlen=6

    character(len=64) , dimension(errstatlen):: errstatname
    INTEGER(KIND=JPIM)           , dimension(errstatlen):: errstatidx

    INTEGER(KIND=JPIM)                                     :: m_final_obs_error, m_obs_error, m_repres_error
    INTEGER(KIND=JPIM)                                     :: m_pers_error, m_fg_error, m_obs_ak_error

!   Sat table
!   ---------

    INTEGER(KIND=JPIM), parameter                     :: satlen=16

    character(len=64) , dimension(satlen)             :: satname
    INTEGER(KIND=JPIM), dimension(satlen)             :: satidx
    INTEGER(KIND=JPIM)                                :: k_satid
    INTEGER(KIND=JPIM)                                :: k_rad, k_resat, k_satob, k_scatt, k_ssmi 
    INTEGER(KIND=JPIM)                                :: k_zenith, k_azimuth, k_solar_zenith, k_solar_azimuth
    INTEGER(KIND=JPIM)                                :: k_gen_centre, k_gen_subcentre, k_datastream
    INTEGER(KIND=JPIM)                                :: k_smos, k_gnssro
    INTEGER(KIND=JPIM)                                :: k_satinst


!   conv table
!   -----------

    INTEGER(KIND=JPIM), parameter                     :: convlen=7

    character(len=64) , dimension(convlen)            :: convname
    INTEGER(KIND=JPIM), dimension(convlen)            :: convidx

    type conv_t
    INTEGER(KIND=JPIM)                                :: n_flight_phase
    INTEGER(KIND=JPIM)                                :: n_anemoht, n_station_type
    INTEGER(KIND=JPIM)                                :: n_sonde_type, n_baroht
    INTEGER(KIND=JPIM)                                :: n_conv_body
    INTEGER(KIND=JPIM)                                :: n_flight_dp_o_dt
    end type conv_t

    type (conv_t)                                     :: idx_conv


!   conv_body table
!   -----------

    INTEGER(KIND=JPIM), parameter                     :: conv_bodylen=3

    character(len=64) , dimension(conv_bodylen)       :: conv_bodyname
    INTEGER(KIND=JPIM), dimension(conv_bodylen)       :: conv_bodyidx

    type conv_body_t
    INTEGER(KIND=JPIM)                                :: n_ppcode
    INTEGER(KIND=JPIM)                                :: n_level
    INTEGER(KIND=JPIM)                                :: n_datum_qcflag
    end type conv_body_t

    type (conv_body_t)                                :: idx_conv_body

!   Radiance table
!   -----------

    INTEGER(KIND=JPIM), parameter                     :: radlen=13

    character(len=64) , dimension(radlen)             :: radname
    INTEGER(KIND=JPIM), dimension(radlen)             :: radidx

    type rad_t
    INTEGER(KIND=JPIM)                                :: r_scanline, r_scanpos, r_typesurf, r_orbit, r_corr_version
    INTEGER(KIND=JPIM)                                :: r_cldcover
    INTEGER(KIND=JPIM)                                :: r_rad_body
    INTEGER(KIND=JPIM)                                :: r_collocated_imager_info
    INTEGER(KIND=JPIM)                                :: r_asr_pclear, r_asr_pcloudy, r_asr_pcloudy_low
    INTEGER(KIND=JPIM)                                :: r_asr_pcloudy_middle, r_asr_pcloudy_high
    end type rad_t

    type (rad_t)                                      :: idx_rad


!   Radiance_body table
!   ---------------

    INTEGER(KIND=JPIM), parameter                     :: radbodylen=4

    character(len=64) , dimension(radbodylen)         :: radbodyname
    INTEGER(KIND=JPIM), dimension(radbodylen)         :: radbodyidx

    type radbody_t
    INTEGER(KIND=JPIM)                                :: r_csr_pclear
    INTEGER(KIND=JPIM)                                :: r_cold_nedt
    INTEGER(KIND=JPIM)                                :: r_warm_nedt
    INTEGER(KIND=JPIM)                                :: r_channel_qc
    end type radbody_t

    type (radbody_t)                                  :: idx_radbody



!   Iasi table
!   -----------

    INTEGER(KIND=JPIM), parameter                     :: collocated_imager_info_len=35

    character(len=64) , dimension(collocated_imager_info_len)             :: collocated_imager_infoname
    INTEGER(KIND=JPIM), dimension(collocated_imager_info_len)             :: collocated_imager_infoidx

    type collocated_imager_info_t
    INTEGER(KIND=JPIM)                                  :: l_provider_qc
    INTEGER(KIND=JPIM)                                  :: l_avhrr_max_cluster
    INTEGER(KIND=JPIM)                                  :: l_avhrr_mean_ir, l_avhrr_stddev_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_mean_vis, l_avhrr_stddev_vis
    INTEGER(KIND=JPIM)                                  :: l_avhrr_coldest_cluster_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_warmest_cluster_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_largest_cluster_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_num_clusters
    INTEGER(KIND=JPIM)                                  :: l_avhrr_stddev_ir2
    INTEGER(KIND=JPIM)                                  :: l_avhrr_frac_cl1, l_avhrr_frac_cl2
    INTEGER(KIND=JPIM)                                  :: l_avhrr_frac_cl3, l_avhrr_frac_cl4
    INTEGER(KIND=JPIM)                                  :: l_avhrr_frac_cl5, l_avhrr_frac_cl6
    INTEGER(KIND=JPIM)                                  :: l_avhrr_frac_cl7
    INTEGER(KIND=JPIM)                                  :: l_avhrr_m_ir1_cl1, l_avhrr_m_ir2_cl1
    INTEGER(KIND=JPIM)                                  :: l_avhrr_m_ir1_cl2, l_avhrr_m_ir2_cl2
    INTEGER(KIND=JPIM)                                  :: l_avhrr_m_ir1_cl3, l_avhrr_m_ir2_cl3
    INTEGER(KIND=JPIM)                                  :: l_avhrr_m_ir1_cl4, l_avhrr_m_ir2_cl4
    INTEGER(KIND=JPIM)                                  :: l_avhrr_m_ir1_cl5, l_avhrr_m_ir2_cl5
    INTEGER(KIND=JPIM)                                  :: l_avhrr_m_ir1_cl6, l_avhrr_m_ir2_cl6
    INTEGER(KIND=JPIM)                                  :: l_avhrr_m_ir1_cl7, l_avhrr_m_ir2_cl7
    INTEGER(KIND=JPIM)                                  :: l_avhrr_fg_ir1, l_avhrr_fg_ir2
    INTEGER(KIND=JPIM)                                  :: l_avhrr_cloud_flag
    end type collocated_imager_info_t

    type (collocated_imager_info_t)                     :: idx_collocated_imager_info


!   satob table
!   -----------

    INTEGER(KIND=JPIM), parameter :: satoblen=14

    character(len=64) , dimension(satoblen):: satobname
    INTEGER(KIND=JPIM)           , dimension(satoblen):: satobidx

    type satob_t
    INTEGER(KIND=JPIM)                                :: l_comp_method, l_instdata, l_dataproc
    INTEGER(KIND=JPIM)                                :: l_QI_fc, l_RFF, l_QI_nofc, l_ee
    INTEGER(KIND=JPIM)                                :: l_segment_size_x, l_segment_size_y, l_tb, l_chan_freq
    INTEGER(KIND=JPIM)                                :: l_ham, l_tcm, l_ls
    end type satob_t

    type (satob_t) :: idx_satob

!   SCATT table

    INTEGER(KIND=JPIM), parameter                       :: scattlen=5

    character(len=64) , dimension(scattlen)  :: scattname
    INTEGER(KIND=JPIM)           , dimension(scattlen)  :: scattidx

    type scatt_t
    INTEGER(KIND=JPIM)                                  :: l_cellno, l_nretr_amb, l_prodflag, l_wvc_qf, l_scatt_body
    end type scatt_t

    type (scatt_t) :: idx_scatt

!   SCATT_BODY table

    INTEGER(KIND=JPIM), parameter                       :: scatt_bodylen=14

    character(len=64) , dimension(scatt_bodylen)        :: scatt_bodyname
    INTEGER(KIND=JPIM)      , dimension(scatt_bodylen)  :: scatt_bodyidx

    type scatt_body_t 
    INTEGER(KIND=JPIM)                                  :: m_azimuth, m_incidence, m_kp, m_invresid
    INTEGER(KIND=JPIM)                                  :: m_mpc
    INTEGER(KIND=JPIM)                                  :: m_kp_qf, m_sigma0_qf, m_sigma0_sm, m_soilmoist_sd
    INTEGER(KIND=JPIM)                                  :: m_soilmoist_cf, m_soilmoist_pf, m_land_fraction
    INTEGER(KIND=JPIM)                                  :: m_wetland_fraction, m_topo_complex
    end type scatt_body_t

    type (scatt_body_t) :: idx_scatt_body

!   SMOS table

    INTEGER(KIND=JPIM), parameter                       :: smoslen=16

    character(len=64) , dimension(smoslen)              :: smosname
    INTEGER(KIND=JPIM), dimension(smoslen)              :: smosidx
    type smos_t
    INTEGER(KIND=JPIM)                                  :: l_snapshot_id, l_grid_point_id, l_electron_count
    INTEGER(KIND=JPIM)                                  :: l_sun_bt, l_snapshot_acc, l_rad_acc_pure
    INTEGER(KIND=JPIM)                                  :: l_rad_acc_cross, l_footprint_axis_1, l_footprint_axis_2
    INTEGER(KIND=JPIM)                                  :: l_polarisation, l_water_fraction, l_incidence_angle
    INTEGER(KIND=JPIM)                                  :: l_faradey_rot_angle, l_pixel_rot_angle
    INTEGER(KIND=JPIM)                                  :: l_info, l_snapshot_quality
    end type smos_t
    type (smos_t) :: idx_smos

!   resat table

    INTEGER(KIND=JPIM), parameter                       :: resatlen=22

    character(len=64) , dimension(resatlen)              :: resatname
    INTEGER(KIND=JPIM), dimension(resatlen)              :: resatidx

    type resat_t
    INTEGER(KIND=JPIM)                                  :: l_instrument_type, l_product_type
    INTEGER(KIND=JPIM)                                  :: l_lat_fovcorner_1, l_lat_fovcorner_2
    INTEGER(KIND=JPIM)                                  :: l_lat_fovcorner_3, l_lat_fovcorner_4
    INTEGER(KIND=JPIM)                                  :: l_lon_fovcorner_1, l_lon_fovcorner_2
    INTEGER(KIND=JPIM)                                  :: l_lon_fovcorner_3, l_lon_fovcorner_4
    INTEGER(KIND=JPIM)                                  :: l_solar_elevation, l_fov
    INTEGER(KIND=JPIM)                                  :: l_cloud_cover    , l_cloud_top_press
    INTEGER(KIND=JPIM)                                  :: l_quality_retrieval, l_number_layers
    INTEGER(KIND=JPIM)                                  :: l_resat_ak
    INTEGER(KIND=JPIM)                                  :: l_snow_ice_indicator, l_surface_type_indicator
    INTEGER(KIND=JPIM)                                  :: l_methane_correction, l_surface_height
    INTEGER(KIND=JPIM)                                  :: l_retrsource
    end type resat_t

    type (resat_t) :: idx_resat

!   resat_averaging_kernel table

    INTEGER(KIND=JPIM), parameter                       :: resat_max_nak=50
    INTEGER(KIND=JPIM), parameter                       :: resat_aklen = 3*resat_max_nak + 1

    character(len=64) , dimension(resat_aklen)  :: resat_akname
    INTEGER(KIND=JPIM), dimension(resat_aklen)  :: resat_akidx

    type resat_ak_t 
    INTEGER(KIND=JPIM)                                  :: m_nak
    INTEGER(KIND=JPIM), dimension(resat_max_nak)         :: m_wak, m_pak, m_apak
    end type resat_ak_t

    type (resat_ak_t) :: idx_resat_ak
 
!   gnssro table
!   ------------------
    INTEGER(KIND=JPIM), parameter                       :: gnssro_len=2
    character(len=64) , dimension(gnssro_len    )       :: gnssro_name
    INTEGER(KIND=JPIM), dimension(gnssro_len    )       :: gnssro_idx

    type gnssro_t
    INTEGER(KIND=JPIM)                                  :: g_radcurv, g_undulation
    end type gnssro_t

    type (gnssro_t)                                     :: idx_gnssro

END MODULE varindex_module
