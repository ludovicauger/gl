 MODULE odb2bufr_varindex_module
#include "tsmbkind.h"

  implicit none

!   hdr table
!   ---------
    INTEGER_M, parameter :: hdrlen=26

    character(len=64) , dimension(hdrlen)  :: hdrname
    INTEGER_M           , dimension(hdrlen)  :: hdridx
    INTEGER_M                                :: i_subtype, i_bufrtype
    INTEGER_M                                :: i_date, i_time, i_statid
    INTEGER_M                                :: i_rdbflag, i_lat, i_lon
    INTEGER_M                                :: i_numlev, i_bufr, i_body
    INTEGER_M                                :: i_varno_presence, i_seqno, i_subsetno
    INTEGER_M                                :: i_stalt, i_anemoht, i_errstat
    INTEGER_M                                :: i_event1, i_event2, i_blacklist, i_status
    INTEGER_M                                :: i_station_type, i_sensor, i_satinst, i_satname_1
    INTEGER_M                                :: i_satname_2



!   body table
!   ----------

    INTEGER_M, parameter :: bodylen=19

    character(len=64) , dimension(bodylen) :: bodyname
    INTEGER_M           , dimension(bodylen) :: bodyidx
    INTEGER_M                                :: j_varno, j_vertco_type
    INTEGER_M                                :: j_rdbflag, j_anflag,j_status
    INTEGER_M                                :: j_event1, j_blacklist, j_entryno
    INTEGER_M                                :: j_press,j_press_rl, j_obsvalue
    INTEGER_M                                :: j_aux1, j_event2, j_ppcode, j_level
    INTEGER_M                                :: j_an_depar,j_fg_depar,j_fg_check_1, j_fg_check_2

!   errstat table
!   -------------

    INTEGER_M, parameter                       :: errstatlen=5

    character(len=64) , dimension(errstatlen):: errstatname
    INTEGER_M           , dimension(errstatlen):: errstatidx

    INTEGER_M                                  :: m_final_obs_error, m_obs_error, m_repres_error
    INTEGER_M                                  :: m_pers_error, m_fg_error

!   update_1 table
!   --------------

    INTEGER_M, parameter :: update_1len=4

    character(len=64) , dimension(update_1len) :: update_1name
    INTEGER_M           , dimension(update_1len) :: update_1idx
    INTEGER_M                                    :: k_initial, k_hires, k_lores, k_final

!   update_2 table
!   --------------

    INTEGER_M, parameter :: update_2len=4

    character(len=64) , dimension(update_2len) :: update_2name
    INTEGER_M           , dimension(update_2len) :: update_2idx
    INTEGER_M                                    :: l_initial, l_hires, l_lores, l_final

!   update_3 table
!   --------------

    INTEGER_M, parameter :: update_3len=4

    character(len=64) , dimension(update_3len) :: update_3name
    INTEGER_M           , dimension(update_3len) :: update_3idx
    INTEGER_M                                    :: n_initial, n_hires, n_lores, n_final


!   satob table
!   -----------

!   integer, parameter :: satoblen=6

!   character(len=64) , dimension(satoblen)    :: satobname
!   integer           , dimension(satoblen)    :: satobidx
!   integer                                    :: m_comp_method, m_instdata, m_dataproc, m_p_old, m_u_old, m_v_old
 

END MODULE odb2bufr_varindex_module
