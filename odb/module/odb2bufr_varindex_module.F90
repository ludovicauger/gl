

 MODULE odb2bufr_varindex_module
USE PARKIND1  ,ONLY : JPIM     ,JPRB

  implicit none

!   hdr table
!   ---------
    INTEGER(KIND=JPIM), parameter :: hdrlen=25

    character(len=64) , dimension(hdrlen)  :: hdrname
    INTEGER(KIND=JPIM)           , dimension(hdrlen)  :: hdridx
    INTEGER(KIND=JPIM)                                :: i_subtype, i_bufrtype
    INTEGER(KIND=JPIM)                                :: i_date, i_time, i_statid
    INTEGER(KIND=JPIM)                                :: i_rdbflag, i_lat, i_lon
    INTEGER(KIND=JPIM)                                :: i_numlev, i_bufr, i_body
    INTEGER(KIND=JPIM)                                :: i_seqno, i_subsetno
    INTEGER(KIND=JPIM)                                :: i_stalt, i_anemoht, i_errstat
    INTEGER(KIND=JPIM)                                :: i_event1, i_event2, i_blacklist, i_status
    INTEGER(KIND=JPIM)                                :: i_station_type
    INTEGER(KIND=JPIM)                                :: i_sensor, i_satinst
    INTEGER(KIND=JPIM)                                :: i_report_description_1
    INTEGER(KIND=JPIM)                                :: i_report_description_2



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

    INTEGER(KIND=JPIM), parameter                       :: errstatlen=5

    character(len=64) , dimension(errstatlen):: errstatname
    INTEGER(KIND=JPIM)           , dimension(errstatlen):: errstatidx

    INTEGER(KIND=JPIM)                                  :: m_final_obs_error, m_obs_error, m_repres_error
    INTEGER(KIND=JPIM)                                  :: m_pers_error, m_fg_error



!   update table

    INTEGER(KIND=JPIM), parameter :: updatelen=4
    INTEGER(KIND=JPIM), parameter :: nxupd=99
    character(len=64) , dimension(updatelen,nxupd) :: updatename
    INTEGER(KIND=JPIM), dimension(updatelen,nxupd) :: updateidx
    INTEGER(KIND=JPIM), dimension(updatelen,nxupd) :: m_update
    INTEGER(KIND=JPIM), dimension(nxupd)           :: im_update



!   satob table
!   -----------

!   INTEGER_M, parameter :: satoblen=6

!   character(len=64)   , dimension(satoblen)    :: satobname
!   INTEGER_M           , dimension(satoblen)    :: satobidx
!   INTEGER_M                                    :: m_comp_method, m_instdata, m_dataproc, m_p_old, m_u_old, m_v_old
 
!   atovs_pred table
!   ----------------

    INTEGER(KIND=JPIM), parameter :: atovs_predlen=17
    character(len=64) , dimension(atovs_predlen) :: atovs_predname
    INTEGER(KIND=JPIM)         , dimension(atovs_predlen) :: atovs_predidx
    INTEGER(KIND=JPIM)                                    :: i_predictor_1, i_predictor_2, i_predictor_3, i_predictor_4 
    INTEGER(KIND=JPIM)                                    :: i_predictor_5, i_predictor_6, i_predictor_7, i_predictor_8
    INTEGER(KIND=JPIM)                                    :: i_predictor_9, i_predictor_10, i_predictor_11, i_predictor_12
    INTEGER(KIND=JPIM)                                    :: i_predictor_13, i_predictor_14, i_predictor_15, i_predictor_16
    INTEGER(KIND=JPIM)                                    :: i_skintemp


!   scatt_body table
!   ----------------

#ifdef BOM
    INTEGER(KIND=JPIM), parameter ::  scatt_bodylen = 13 + 2
#else
    INTEGER(KIND=JPIM), parameter ::  scatt_bodylen=15
#endif
    character(len=64) , dimension(scatt_bodylen) :: scatt_bodyname
    INTEGER(KIND=JPIM)         , dimension(scatt_bodylen) :: scatt_bodyidx
    INTEGER(KIND=JPIM)                                    :: m_azimuth, m_incidence, m_Kp, m_invresid
    INTEGER(KIND=JPIM)                                    :: m_dirskill, m_mpc
    INTEGER(KIND=JPIM)                                    :: m_kp_qf, m_sigma0_qf, m_sigma0_sm, m_soilmoist_sd
    INTEGER(KIND=JPIM)                                    :: m_soilmoist_cf, m_soilmoist_pf, m_land_fraction
    INTEGER(KIND=JPIM)                                    :: m_wetland_fraction, m_topo_complex

!   scatt table
!   -----------

    INTEGER(KIND=JPIM), parameter :: scattlen=4
    character(len=64) , dimension(scattlen) :: scattname
    INTEGER(KIND=JPIM)         , dimension(scattlen) :: scattidx
    INTEGER(KIND=JPIM)                               :: l_cellno, l_nretr_amb, l_prodflag, l_wvc_qf


END MODULE odb2bufr_varindex_module
