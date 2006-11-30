
 MODULE odb2bufr_varindex_module
USE PARKIND1  ,ONLY : JPIM     ,JPRB

  implicit none

!   hdr table
!   ---------
    INTEGER(KIND=JPIM), parameter :: hdrlen=26

    character(len=64) , dimension(hdrlen)  :: hdrname
    INTEGER(KIND=JPIM)           , dimension(hdrlen)  :: hdridx
    INTEGER(KIND=JPIM)                                :: i_subtype, i_bufrtype
    INTEGER(KIND=JPIM)                                :: i_date, i_time, i_statid
    INTEGER(KIND=JPIM)                                :: i_rdbflag, i_lat, i_lon
    INTEGER(KIND=JPIM)                                :: i_numlev, i_bufr, i_body
    INTEGER(KIND=JPIM)                                :: i_varno_presence, i_seqno, i_subsetno
    INTEGER(KIND=JPIM)                                :: i_stalt, i_anemoht, i_errstat
    INTEGER(KIND=JPIM)                                :: i_event1, i_event2, i_blacklist, i_status
    INTEGER(KIND=JPIM)                                :: i_station_type, i_sensor, i_satinst, i_satname_1
    INTEGER(KIND=JPIM)                                :: i_satname_2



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

    INTEGER(KIND=JPIM)                                  :: m_final_obs_error, m_obs_error, m_repres_error
    INTEGER(KIND=JPIM)                                  :: m_pers_error, m_fg_error

!   update_1 table
!   --------------

    INTEGER(KIND=JPIM), parameter :: update_1len=4

    character(len=64) , dimension(update_1len) :: update_1name
    INTEGER(KIND=JPIM)           , dimension(update_1len) :: update_1idx
    INTEGER(KIND=JPIM)                                    :: k_initial, k_hires, k_lores, k_final

!   update_2 table
!   --------------

    INTEGER(KIND=JPIM), parameter :: update_2len=4

    character(len=64) , dimension(update_2len) :: update_2name
    INTEGER(KIND=JPIM)           , dimension(update_2len) :: update_2idx
    INTEGER(KIND=JPIM)                                    :: l_initial, l_hires, l_lores, l_final

!   update_3 table
!   --------------

    INTEGER(KIND=JPIM), parameter :: update_3len=4

    character(len=64) , dimension(update_3len) :: update_3name
    INTEGER(KIND=JPIM)           , dimension(update_3len) :: update_3idx
    INTEGER(KIND=JPIM)                                    :: n_initial, n_hires, n_lores, n_final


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

    INTEGER(KIND=JPIM), parameter ::  scatt_bodylen=9
    character(len=64) , dimension(scatt_bodylen) :: scatt_bodyname
    INTEGER(KIND=JPIM)         , dimension(scatt_bodylen) :: scatt_bodyidx
    INTEGER(KIND=JPIM)                                    :: m_azimuth, m_incidence, m_Kp, m_invresid_1, m_invresid_2 
    INTEGER(KIND=JPIM)                                    :: m_dirskill, m_mpc, m_wvc_qf, m_nretr_amb

!   scatt table
!   -----------

    INTEGER(KIND=JPIM), parameter :: scattlen=5
    character(len=64) , dimension(scattlen) :: scattname
    INTEGER(KIND=JPIM)         , dimension(scattlen) :: scattidx
    INTEGER(KIND=JPIM)                               :: l_track
    INTEGER(KIND=JPIM)                               :: l_cellno, l_prodflag, l_uwi_esa_1, l_uwi_esa_2 


END MODULE odb2bufr_varindex_module
