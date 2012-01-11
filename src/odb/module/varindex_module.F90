MODULE varindex_module
USE PARKIND1  ,ONLY : JPIM
USE init_module

  implicit none

!   hdr table
!   ---------
    INTEGER(KIND=JPIM), parameter :: hdrlen=41+MAX_number_of_updates

    character(len=64) , dimension(hdrlen)  :: hdrname
    INTEGER(KIND=JPIM)           , dimension(hdrlen)      :: hdridx
    INTEGER(KIND=JPIM)                                    :: i_subtype, i_bufrtype
    INTEGER(KIND=JPIM)                                    :: i_date, i_time, i_statid, i_ident
    INTEGER(KIND=JPIM)                                    :: i_rdbflag, i_lat, i_lon
    INTEGER(KIND=JPIM)                                    :: i_numlev, i_bufr, i_body
    INTEGER(KIND=JPIM)                                    :: i_seqno, i_subsetno
    INTEGER(KIND=JPIM)                                    :: i_stalt, i_anemoht, i_errstat, i_station_type
    INTEGER(KIND=JPIM)                                    :: i_sonde_type, i_baroht, i_sat
    INTEGER(KIND=JPIM)                                    :: i_satinst
    INTEGER(KIND=JPIM)                                    :: i_report_description_1
    INTEGER(KIND=JPIM)                                    :: i_report_description_2
    INTEGER(KIND=JPIM)                                    :: i_satem_instdata, i_satem_dataproc
    INTEGER(KIND=JPIM)                                    :: i_event1, i_blacklist, i_event2, i_status
    INTEGER(KIND=JPIM)                                    :: i_retrtype, i_radcurv, i_limb_azimuth, i_undulation
    INTEGER(KIND=JPIM)                                    :: i_flight_phase
    INTEGER(KIND=JPIM), dimension(MAX_number_of_updates)  :: i_update
    INTEGER(KIND=JPIM)                                    :: i_distribtype
    INTEGER(KIND=JPIM)                                    :: i_groupid, i_reportype, i_obstype, i_codetype, i_sensor
!   body table
!   ----------

    INTEGER(KIND=JPIM), parameter :: bodylen=21

    character(len=64) , dimension(bodylen) :: bodyname
    INTEGER(KIND=JPIM)           , dimension(bodylen) :: bodyidx
    INTEGER(KIND=JPIM)                                :: j_varno, j_vertco_type
    INTEGER(KIND=JPIM)                                :: j_rdbflag, j_anflag,j_status
    INTEGER(KIND=JPIM)                                :: j_event1, j_blacklist, j_entryno
    INTEGER(KIND=JPIM)                                :: j_press,j_press_rl, j_obsvalue
    INTEGER(KIND=JPIM)                                :: j_aux_1, j_event2, j_ppcode, j_level
    INTEGER(KIND=JPIM)                                :: j_an_depar,j_fg_depar,j_fg_check_1, j_fg_check_2
    INTEGER(KIND=JPIM)                                :: j_biascorr, j_nlayer

!   errstat table
!   -------------

    INTEGER(KIND=JPIM), parameter                       :: errstatlen=6

    character(len=64) , dimension(errstatlen):: errstatname
    INTEGER(KIND=JPIM)           , dimension(errstatlen):: errstatidx

    INTEGER(KIND=JPIM)                                     :: m_final_obs_error, m_obs_error, m_repres_error
    INTEGER(KIND=JPIM)                                     :: m_pers_error, m_fg_error, m_obs_ak_error

!   update table
!   --------------

    INTEGER(KIND=JPIM), parameter :: updatelen=4
    INTEGER(KIND=JPIM), parameter :: nxupd=99
    character(len=64) , dimension(updatelen,nxupd) :: updatename
    INTEGER(KIND=JPIM), dimension(updatelen,nxupd) :: updateidx
    INTEGER(KIND=JPIM), dimension(updatelen,nxupd) :: m_update
    INTEGER(KIND=JPIM), dimension(nxupd)           :: im_update

!   Sat table
!   ---------

    INTEGER(KIND=JPIM), parameter                     :: satlen=17

    character(len=64) , dimension(satlen)             :: satname
    INTEGER(KIND=JPIM), dimension(satlen)             :: satidx
    INTEGER(KIND=JPIM)                                :: k_satid
    INTEGER(KIND=JPIM)                                :: k_rad, k_reo3, k_satob, k_scatt, k_ssmi , k_atovs
    INTEGER(KIND=JPIM)                                :: k_zenith, k_azimuth, k_solar_zenith, k_solar_azimuth
    INTEGER(KIND=JPIM)                                :: k_aeolus_hdr, k_gen_centre, k_gen_subcentre, k_datastream
    INTEGER(KIND=JPIM)                                :: k_smos
    INTEGER(KIND=JPIM)                                :: k_satinst


!   Radiance table
!   -----------

    INTEGER(KIND=JPIM), parameter                     :: radlen=5

    character(len=64) , dimension(radlen)             :: radname
    INTEGER(KIND=JPIM), dimension(radlen)             :: radidx

    type rad_t
    INTEGER(KIND=JPIM)                                :: r_scanline, r_scanpos, r_typesurf, r_orbit
    INTEGER(KIND=JPIM)                                :: r_iasi
    end type rad_t

    type (rad_t)                                      :: idx_rad


!   Iasi table
!   -----------

    INTEGER(KIND=JPIM), parameter                     :: iasilen=10

    character(len=64) , dimension(iasilen)             :: iasiname
    INTEGER(KIND=JPIM), dimension(iasilen)             :: iasiidx

    type iasi_t
    INTEGER(KIND=JPIM)                                  :: l_provider_qc
    INTEGER(KIND=JPIM)                                  :: l_avhrr_max_cluster
    INTEGER(KIND=JPIM)                                  :: l_avhrr_mean_ir, l_avhrr_stddev_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_mean_vis, l_avhrr_stddev_vis
    INTEGER(KIND=JPIM)                                  :: l_avhrr_coldest_cluster_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_warmest_cluster_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_largest_cluster_ir
    INTEGER(KIND=JPIM)                                  :: l_avhrr_num_clusters
    end type iasi_t

    type (iasi_t)                                      :: idx_iasi


!   Atovs table
!   -----------

    INTEGER(KIND=JPIM), parameter                       :: atovslen=1

    character(len=64) , dimension(atovslen)  :: atovsname
    INTEGER(KIND=JPIM)           , dimension(atovslen)  :: atovsidx

    type atovs_t
    INTEGER(KIND=JPIM)                                  :: l_cldcover
    end type atovs_t

    type (atovs_t) :: idx_atovs

!   satob table
!   -----------

#ifdef BOM
    INTEGER(KIND=JPIM), parameter :: satoblen = 11 + 4
#else
    INTEGER(KIND=JPIM), parameter :: satoblen=14
#endif

    character(len=64) , dimension(satoblen):: satobname
    INTEGER(KIND=JPIM)           , dimension(satoblen):: satobidx

    type satob_t
    INTEGER(KIND=JPIM)                                :: l_comp_method, l_instdata, l_dataproc
    INTEGER(KIND=JPIM)                                :: l_QI_1, l_QI_2, l_QI_3
    INTEGER(KIND=JPIM)                                :: l_segment_size_x, l_segment_size_y, l_zenith, l_tb, l_chan_freq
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

#ifdef BOM
! plus sel_wnd_indx, prcp_prob
    INTEGER(KIND=JPIM), parameter                       :: scatt_bodylen = 13 + 2
#else
    INTEGER(KIND=JPIM), parameter                       :: scatt_bodylen=13+2
#endif

    character(len=64) , dimension(scatt_bodylen)        :: scatt_bodyname
    INTEGER(KIND=JPIM)      , dimension(scatt_bodylen)  :: scatt_bodyidx

    type scatt_body_t 
    INTEGER(KIND=JPIM)                                  :: m_azimuth, m_incidence, m_kp, m_invresid
    INTEGER(KIND=JPIM)                                  :: m_dirskill, m_mpc
    INTEGER(KIND=JPIM)                                  :: m_kp_qf, m_sigma0_qf, m_sigma0_sm, m_soilmoist_sd
    INTEGER(KIND=JPIM)                                  :: m_soilmoist_cf, m_soilmoist_pf, m_land_fraction
#ifdef BOM
      Integer(Kind=JPIM) :: m_sel_wnd_indx, m_prcp_prob
#endif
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

!   reo3 table

    INTEGER(KIND=JPIM), parameter                       :: reo3len=22

    character(len=64) , dimension(reo3len)              :: reo3name
    INTEGER(KIND=JPIM), dimension(reo3len)              :: reo3idx

    type reo3_t
    INTEGER(KIND=JPIM)                                  :: l_instrument_type, l_product_type
    INTEGER(KIND=JPIM)                                  :: l_lat_fovcorner_1, l_lat_fovcorner_2
    INTEGER(KIND=JPIM)                                  :: l_lat_fovcorner_3, l_lat_fovcorner_4
    INTEGER(KIND=JPIM)                                  :: l_lon_fovcorner_1, l_lon_fovcorner_2
    INTEGER(KIND=JPIM)                                  :: l_lon_fovcorner_3, l_lon_fovcorner_4
    INTEGER(KIND=JPIM)                                  :: l_solar_elevation, l_fov
    INTEGER(KIND=JPIM)                                  :: l_cloud_cover    , l_cloud_top_press
    INTEGER(KIND=JPIM)                                  :: l_quality_retrieval, l_number_layers
    INTEGER(KIND=JPIM)                                  :: l_reo3_body
    INTEGER(KIND=JPIM)                                  :: l_snow_ice_indicator, l_surface_type_indicator
    INTEGER(KIND=JPIM)                                  :: l_methane_correction, l_surface_height
    INTEGER(KIND=JPIM)                                  :: l_retrsource
    end type reo3_t

    type (reo3_t) :: idx_reo3

!   reo3_body table

    INTEGER(KIND=JPIM), parameter                       :: reo3_max_nak=50
    INTEGER(KIND=JPIM), parameter                       :: reo3_bodylen = 3*reo3_max_nak + 1

    character(len=64) , dimension(reo3_bodylen)  :: reo3_bodyname
    INTEGER(KIND=JPIM), dimension(reo3_bodylen)  :: reo3_bodyidx

    type reo3_body_t 
    INTEGER(KIND=JPIM)                                  :: m_nak
    INTEGER(KIND=JPIM), dimension(reo3_max_nak)         :: m_wak, m_pak, m_apak
    end type reo3_body_t

    type (reo3_body_t) :: idx_reo3_body
 
!   atovs_pred table

    INTEGER(KIND=JPIM), parameter                       :: atovs_predlen=17

    character(len=64)   , dimension(atovs_predlen) :: atovs_predname
    INTEGER(KIND=JPIM)           , dimension(atovs_predlen) :: atovs_predidx
    type atovs_pred_t
    INTEGER(KIND=JPIM)                                  :: i_predictor_1, i_predictor_2,i_predictor_3,i_predictor_4
    INTEGER(KIND=JPIM)                                  :: i_predictor_5, i_predictor_6,i_predictor_7,i_predictor_8
    INTEGER(KIND=JPIM)                                  :: i_predictor_9, i_predictor_10, i_predictor_11, i_predictor_12
    INTEGER(KIND=JPIM)                                  :: i_predictor_13,i_predictor_14, i_predictor_15, i_predictor_16
    INTEGER(KIND=JPIM)                                  :: i_skintemp
    end type atovs_pred_t

    type (atovs_pred_t) :: idx_atovs_pred

!   Aeolus header table
!   -----------
    INTEGER(KIND=JPIM), parameter                       :: aeolus_hdr_len=28

    character(len=64) , dimension(aeolus_hdr_len)       :: aeolus_hdr_name
    INTEGER(KIND=JPIM), dimension(aeolus_hdr_len)       :: aeolus_hdr_idx

    type aeolus_hdr_t
    INTEGER(KIND=JPIM)                                  :: l_hdrflag

    INTEGER(KIND=JPIM)                                  :: l_aeolus_1b
    INTEGER(KIND=JPIM)                                  :: l_aeolus_auxmet
    INTEGER(KIND=JPIM)                                  :: l_aeolus_2b
    INTEGER(KIND=JPIM)                                  :: l_aeolus_hdr_cal

    INTEGER(KIND=JPIM)                                  :: l_productname_1
    INTEGER(KIND=JPIM)                                  :: l_geoid_seprtn

    INTEGER(KIND=JPIM)                                  :: l_mie_gwdhls
    INTEGER(KIND=JPIM)                                  :: l_mie_gwdhlswt
    INTEGER(KIND=JPIM)                                  :: l_ray_gwdhls
    INTEGER(KIND=JPIM)                                  :: l_ray_gwdhlswt

    INTEGER(KIND=JPIM)                                  :: l_laser_wavlen
    INTEGER(KIND=JPIM)                                  :: l_mie_ErrQuant_1
    INTEGER(KIND=JPIM)                                  :: l_ray_ErrQuant_1
    INTEGER(KIND=JPIM)                                  :: l_tripod_corrn_1

    INTEGER(KIND=JPIM)                                  :: l_mie_calib_valid

    INTEGER(KIND=JPIM)                                  :: l_mie_msmnsens
    INTEGER(KIND=JPIM)                                  :: l_mie_mszrfreq
    INTEGER(KIND=JPIM)                                  :: l_mie_msrspesd
    INTEGER(KIND=JPIM)                                  :: l_mie_rpmnsens

    INTEGER(KIND=JPIM)                                  :: l_ray_calib_valid

    INTEGER(KIND=JPIM)                                  :: l_ray_msmnsens
    INTEGER(KIND=JPIM)                                  :: l_ray_mszrfreq
    INTEGER(KIND=JPIM)                                  :: l_ray_msrspesd
    INTEGER(KIND=JPIM)                                  :: l_ray_rpmnsens

    INTEGER(KIND=JPIM)                                  :: l_dem_int_lat
    INTEGER(KIND=JPIM)                                  :: l_dem_int_lon
    INTEGER(KIND=JPIM)                                  :: l_dem_int_alt

    end type aeolus_hdr_t

    type (aeolus_hdr_t) :: idx_aeolus_hdr

!   Aeolus header table (calib data @LINK'ed down from the Aeolus header table -proper)
!   -----------
    INTEGER(KIND=JPIM), parameter                       :: aeolus_hdr_cal_len=11

    character(len=64) , dimension(aeolus_hdr_cal_len) :: aeolus_hdr_cal_name
    INTEGER(KIND=JPIM), dimension(aeolus_hdr_cal_len) :: aeolus_hdr_cal_idx

    type aeolus_hdr_cal_t

    INTEGER(KIND=JPIM)                                  :: l_calib_stepno

    INTEGER(KIND=JPIM)                                  :: l_mie_frequency_offset
    INTEGER(KIND=JPIM)                                  :: l_mie_meas_response
    INTEGER(KIND=JPIM)                                  :: l_mie_meas_response_err
    INTEGER(KIND=JPIM)                                  :: l_mie_ref_pulse_response
    INTEGER(KIND=JPIM)                                  :: l_mie_ref_pulse_response_err

    INTEGER(KIND=JPIM)                                  :: l_ray_frequency_offset
    INTEGER(KIND=JPIM)                                  :: l_ray_meas_response
    INTEGER(KIND=JPIM)                                  :: l_ray_meas_response_err
    INTEGER(KIND=JPIM)                                  :: l_ray_ref_pulse_response
    INTEGER(KIND=JPIM)                                  :: l_ray_ref_pulse_response_err

    end type aeolus_hdr_cal_t

    type (aeolus_hdr_cal_t) :: idx_aeolus_hdr_cal

!   Aeolus 1b table
!   -----------
    INTEGER(KIND=JPIM), parameter                       :: aeolus_1b_len=20

    character(len=64) , dimension(aeolus_1b_len)        :: aeolus_1b_name
    INTEGER(KIND=JPIM), dimension(aeolus_1b_len)        :: aeolus_1b_idx

    type aeolus_1b_t
    INTEGER(KIND=JPIM)                                  :: m_azimuth
    INTEGER(KIND=JPIM)                                  :: m_channel
    INTEGER(KIND=JPIM)                                  :: m_aeolus_bin1b
    INTEGER(KIND=JPIM)                                  :: m_aeolus_meas
    INTEGER(KIND=JPIM)                                  :: m_lat
    INTEGER(KIND=JPIM)                                  :: m_lon
    INTEGER(KIND=JPIM)                                  :: m_altitude

    INTEGER(KIND=JPIM)                                  :: m_aocs_los_velocity
    INTEGER(KIND=JPIM)                                  :: m_scattering_ratio

    INTEGER(KIND=JPIM)                                  :: m_mie_ref_pulse_1
    INTEGER(KIND=JPIM)                                  :: m_ray_a_ref_pulse
    INTEGER(KIND=JPIM)                                  :: m_ray_b_ref_pulse
    INTEGER(KIND=JPIM)                                  :: m_mie_meas_data_1

    INTEGER(KIND=JPIM)                                  :: m_mie_useful_signal
    INTEGER(KIND=JPIM)                                  :: m_ray_a_useful_signal
    INTEGER(KIND=JPIM)                                  :: m_ray_b_useful_signal

    INTEGER(KIND=JPIM)                                  :: m_msbininvalid
    INTEGER(KIND=JPIM)                                  :: m_mie_snr
    INTEGER(KIND=JPIM)                                  :: m_raya_snr
    INTEGER(KIND=JPIM)                                  :: m_rayb_snr

    end type aeolus_1b_t

    type (aeolus_1b_t) :: idx_aeolus_1b

!   Aeolus Auxmet table
!   -----------
    INTEGER(KIND=JPIM), parameter                       :: aeolus_auxmet_len=18

    character(len=64) , dimension(aeolus_auxmet_len)    :: aeolus_auxmet_name
    INTEGER(KIND=JPIM), dimension(aeolus_auxmet_len)    :: aeolus_auxmet_idx

    type aeolus_auxmet_t
    INTEGER(KIND=JPIM)                                  :: m_lat
    INTEGER(KIND=JPIM)                                  :: m_lon
    INTEGER(KIND=JPIM)                                  :: m_lev
    INTEGER(KIND=JPIM)                                  :: m_ptop
    INTEGER(KIND=JPIM)                                  :: m_pnom
    INTEGER(KIND=JPIM)                                  :: m_ztop
    INTEGER(KIND=JPIM)                                  :: m_znom
    INTEGER(KIND=JPIM)                                  :: m_u
    INTEGER(KIND=JPIM)                                  :: m_v
    INTEGER(KIND=JPIM)                                  :: m_t
    INTEGER(KIND=JPIM)                                  :: m_rh
    INTEGER(KIND=JPIM)                                  :: m_q
    INTEGER(KIND=JPIM)                                  :: m_cc
    INTEGER(KIND=JPIM)                                  :: m_clwc
    INTEGER(KIND=JPIM)                                  :: m_ciwc
    INTEGER(KIND=JPIM)                                  :: m_error_t
    INTEGER(KIND=JPIM)                                  :: m_error_rh
    INTEGER(KIND=JPIM)                                  :: m_error_p
    end type aeolus_auxmet_t

    type (aeolus_auxmet_t) :: idx_aeolus_auxmet

!   Aeolus 2b table
!   -----------
    INTEGER(KIND=JPIM), parameter                       :: aeolus_2b_len=10

    character(len=64) , dimension(aeolus_2b_len)        :: aeolus_2b_name
    INTEGER(KIND=JPIM), dimension(aeolus_2b_len)        :: aeolus_2b_idx

    type aeolus_2b_t
    INTEGER(KIND=JPIM)                                  :: m_azimuth
    INTEGER(KIND=JPIM)                                  :: m_channel
    INTEGER(KIND=JPIM)                                  :: m_bin2b
    INTEGER(KIND=JPIM)                                  :: m_hlos_method
    INTEGER(KIND=JPIM)                                  :: m_cog_lat
    INTEGER(KIND=JPIM)                                  :: m_cog_lon
    INTEGER(KIND=JPIM)                                  :: m_cog_zbase
    INTEGER(KIND=JPIM)                                  :: m_cog_ztop
    INTEGER(KIND=JPIM)                                  :: m_hlos
    INTEGER(KIND=JPIM)                                  :: m_hlos_err
    end type aeolus_2b_t

    type (aeolus_2b_t) :: idx_aeolus_2b

END MODULE varindex_module
