
 MODULE varindex_module
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE init_module

  implicit none

!   hdr table
!   ---------
    INTEGER(KIND=JPIM), parameter :: hdrlen=36+MAX_number_of_updates

    character(len=64) , dimension(hdrlen)  :: hdrname
    INTEGER(KIND=JPIM)           , dimension(hdrlen)  :: hdridx
    INTEGER(KIND=JPIM)                                :: i_subtype, i_bufrtype
    INTEGER(KIND=JPIM)                                :: i_date, i_time, i_statid, i_ident
    INTEGER(KIND=JPIM)                                :: i_rdbflag, i_lat, i_lon
    INTEGER(KIND=JPIM)                                :: i_numlev, i_bufr, i_body
    INTEGER(KIND=JPIM)                                :: i_varno_presence, i_seqno, i_subsetno
    INTEGER(KIND=JPIM)                                :: i_stalt, i_anemoht, i_errstat, i_station_type
    INTEGER(KIND=JPIM)                                :: i_sonde_type, i_baroht, i_sat, i_sensor
    INTEGER(KIND=JPIM)                                :: i_satinst, i_satname_1, i_satname_2
    INTEGER(KIND=JPIM)                                :: i_satem_instdata, i_satem_dataproc
    INTEGER(KIND=JPIM)                                :: i_event1, i_blacklist, i_event2, i_status
    INTEGER(KIND=JPIM)                                :: i_retrtype, i_radcurv, i_limb_azimuth, i_undulation
    INTEGER(KIND=JPIM), dimension(MAX_number_of_updates)  :: i_update
!   body table
!   ----------

    INTEGER(KIND=JPIM), parameter :: bodylen=20

    character(len=64) , dimension(bodylen) :: bodyname
    INTEGER(KIND=JPIM)           , dimension(bodylen) :: bodyidx
    INTEGER(KIND=JPIM)                                :: j_varno, j_vertco_type
    INTEGER(KIND=JPIM)                                :: j_rdbflag, j_anflag,j_status
    INTEGER(KIND=JPIM)                                :: j_event1, j_blacklist, j_entryno
    INTEGER(KIND=JPIM)                                :: j_press,j_press_rl, j_obsvalue
    INTEGER(KIND=JPIM)                                :: j_aux_1, j_event2, j_ppcode, j_level
    INTEGER(KIND=JPIM)                                :: j_an_depar,j_fg_depar,j_fg_check_1, j_fg_check_2
    INTEGER(KIND=JPIM)                                :: j_biascorr

!   errstat table
!   -------------

    INTEGER(KIND=JPIM), parameter                       :: errstatlen=5

    character(len=64) , dimension(errstatlen):: errstatname
    INTEGER(KIND=JPIM)           , dimension(errstatlen):: errstatidx

    INTEGER(KIND=JPIM)                                     :: m_final_obs_error, m_obs_error, m_repres_error
    INTEGER(KIND=JPIM)                                     :: m_pers_error, m_fg_error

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

    INTEGER(KIND=JPIM), parameter                     :: satlen=6

    character(len=64) , dimension(satlen)  :: satname
    INTEGER(KIND=JPIM)           , dimension(satlen)  :: satidx
    INTEGER(KIND=JPIM)                                :: k_satid, k_reo3, k_satob, k_scatt, k_ssmi , k_atovs

!   Atovs table
!   -----------

    INTEGER(KIND=JPIM), parameter                       :: atovslen=8

    character(len=64) , dimension(atovslen)  :: atovsname
    INTEGER(KIND=JPIM)           , dimension(atovslen)  :: atovsidx

    type atovs_t
    INTEGER(KIND=JPIM)                                  :: l_scanline, l_fov, l_station_height, l_zenith
    INTEGER(KIND=JPIM)                                  :: l_bearing_azimuth, l_solar_zenith, l_solar_azimuth
    INTEGER(KIND=JPIM)                                  :: l_cldcover
    end type atovs_t

    type (atovs_t) :: idx_atovs

!   SSMI table

    INTEGER(KIND=JPIM), parameter                       :: ssmilen=6

    character(len=64) , dimension(ssmilen)  :: ssminame
    INTEGER(KIND=JPIM)           , dimension(ssmilen)  :: ssmiidx

    type ssmi_t
    INTEGER(KIND=JPIM)                                  :: l_orbit, l_scanline, l_scanpos, l_typesurf
    INTEGER(KIND=JPIM)                                  :: l_vertsign, l_zenith
    end type ssmi_t

    type (ssmi_t) :: idx_ssmi

!   satob table
!   -----------

    INTEGER(KIND=JPIM), parameter :: satoblen=11

    character(len=64) , dimension(satoblen):: satobname
    INTEGER(KIND=JPIM)           , dimension(satoblen):: satobidx

    type satob_t
    INTEGER(KIND=JPIM)                                :: l_comp_method, l_instdata, l_dataproc
    INTEGER(KIND=JPIM)                                :: l_QI_1, l_QI_2, l_QI_3
    INTEGER(KIND=JPIM)                                :: l_segment_size_x, l_segment_size_y, l_zenith, l_tb, l_chan_freq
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

    INTEGER(KIND=JPIM), parameter                       :: scatt_bodylen=13

    character(len=64) , dimension(scatt_bodylen)        :: scatt_bodyname
    INTEGER(KIND=JPIM)      , dimension(scatt_bodylen)  :: scatt_bodyidx

    type scatt_body_t 
    INTEGER(KIND=JPIM)                                  :: m_azimuth, m_incidence, m_kp, m_invresid
    INTEGER(KIND=JPIM)                                  :: m_dirskill, m_mpc
    INTEGER(KIND=JPIM)                                  :: m_kp_qf, m_sigma0_qf, m_sigma0_sm, m_soilmoist_sd
    INTEGER(KIND=JPIM)                                  :: m_soilmoist_cf, m_soilmoist_pf, m_land_fraction
    end type scatt_body_t

    type (scatt_body_t) :: idx_scatt_body

!   reo3 table

    INTEGER(KIND=JPIM), parameter                       :: reo3len=16

    character(len=64) , dimension(reo3len)  :: reo3name
    INTEGER(KIND=JPIM)           , dimension(reo3len)  :: reo3idx

    type reo3_t
    INTEGER(KIND=JPIM)                                  :: l_instrument_type, l_product_type
    INTEGER(KIND=JPIM)                                  :: l_lat_fovcorner_1, l_lat_fovcorner_2
    INTEGER(KIND=JPIM)                                  :: l_lat_fovcorner_3, l_lat_fovcorner_4
    INTEGER(KIND=JPIM)                                  :: l_lon_fovcorner_1, l_lon_fovcorner_2
    INTEGER(KIND=JPIM)                                  :: l_lon_fovcorner_3, l_lon_fovcorner_4
    INTEGER(KIND=JPIM)                                  :: l_solar_elevation, l_fov
    INTEGER(KIND=JPIM)                                  :: l_cloud_cover    , l_cloud_top_press
    INTEGER(KIND=JPIM)                                  :: l_quality_retrieval, l_number_layers
    end type reo3_t

    type (reo3_t) :: idx_reo3
 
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

END MODULE varindex_module
