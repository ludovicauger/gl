       subroutine get_varindex(h)
#include "tsmbkind.h"
!
!
!**** *get_varindex*
!
!
!     Purpose.
!     --------
!
! 
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

USE odb_module
USE varindex_module

      implicit none

 INTEGER_M, intent(in)  :: h

 INTEGER_M              :: rc

!   !-- Get ODBtable components indices for hdr

    hdrname=' '
    hdrname( 1)='subtype'
    hdrname( 2)='bufrtype'
    hdrname( 3)='date'
    hdrname( 4)='time'
    hdrname( 5)='statid'
    hdrname( 6)='rdbflag'
    hdrname( 7)='lat'
    hdrname( 8)='lon'
    hdrname( 9)='numlev'
    hdrname(10)='varno_presence'
    hdrname(11)='linkoffset(bufr)'
    hdrname(12)='linkoffset(body)'
    hdrname(13)='seqno'
    hdrname(14)='subsetno'
    hdrname(15)='stalt'
    hdrname(16)='anemoht'
    hdrname(17)='linkoffset(errstat)'
    hdrname(18)='station_type'
    hdrname(19)='baroht'
    hdrname(20)='ident'
    hdrname(21)='linkoffset(sat)'
    hdrname(22)='sensor'
    hdrname(23)='sonde_type'
    hdrname(24)='satinst'
    hdrname(25)='satname_1'
    hdrname(26)='satname_2'

    rc = ODB_varindex(h, '@hdr',hdrname(1:hdrlen), hdridx(1:hdrlen))

    i_subtype       = hdridx(1)
    i_bufrtype      = hdridx(2)
    i_date          = hdridx(3)
    i_time          = hdridx(4)
    i_statid        = hdridx(5)
    i_rdbflag       = hdridx(6)
    i_lat           = hdridx(7)
    i_lon           = hdridx(8)
    i_numlev        = hdridx(9)
    i_varno_presence= hdridx(10)
    i_bufr          = hdridx(11)
    i_body          = hdridx(12)
    i_seqno         = hdridx(13)
    i_subsetno      = hdridx(14)
    i_stalt         = hdridx(15)
    i_anemoht       = hdridx(16)
    i_errstat       = hdridx(17)
    i_station_type  = hdridx(18)
    i_baroht        = hdridx(19)
    i_ident         = hdridx(20)
    i_sat           = hdridx(21)
    i_sensor        = hdridx(22)
    i_sonde_type    = hdridx(23)
    i_satinst       = hdridx(24)
    i_satname_1     = hdridx(25)
    i_satname_2     = hdridx(26)

!-- Get ODBtable components indices for body

    bodyname=' '
    bodyname( 1)='varno'
    bodyname( 2)='vertco_type'
    bodyname( 3)='rdbflag'
    bodyname( 4)='anflag'
    bodyname( 5)='status'
    bodyname( 6)='event1'
    bodyname( 7)='blacklist'
    bodyname( 8)='entryno'
    bodyname( 9)='press'
    bodyname(10)='press_rl'
    bodyname(11)='obsvalue'
    bodyname(12)='aux1'
    bodyname(13)='event2'
    bodyname(14)='ppcode'
    bodyname(15)='level'
    bodyname(16)='an_depar'
    bodyname(17)='fg_depar'
    bodyname(18)='fg_check_1'
    bodyname(19)='fg_check_2'
    bodyname(20)='biascorr'

    rc = ODB_varindex(h, '@body', bodyname(1:bodylen), bodyidx(1:bodylen))

    j_varno      =bodyidx( 1)
    j_vertco_type=bodyidx( 2)
    j_rdbflag    =bodyidx( 3)
    j_anflag     =bodyidx( 4)
    j_status     =bodyidx( 5)
    j_event1     =bodyidx( 6)
    j_blacklist  =bodyidx( 7)
    j_entryno    =bodyidx( 8)
    j_press      =bodyidx( 9)
    j_press_rl   =bodyidx(10)
    j_obsvalue   =bodyidx(11)
    j_aux1       =bodyidx(12)
    j_event2     =bodyidx(13)
    j_ppcode     =bodyidx(14)
    j_level      =bodyidx(15)
    j_an_depar   =bodyidx(16)
    j_fg_depar   =bodyidx(17)
    j_fg_check_1 =bodyidx(18)
    j_fg_check_2 =bodyidx(19)
    j_biascorr   =bodyidx(20)

!-- Get ODBtable components for errstat

    errstatname=' '
    errstatname( 1)='final_obs_error'
    errstatname( 2)='obs_error'
    errstatname( 3)='repres_error'
    errstatname( 4)='pers_error'
    errstatname( 5)='fg_error'

    rc = ODB_varindex(h, '@errstat', errstatname(1:errstatlen), errstatidx(1:errstatlen))

    m_final_obs_error = errstatidx( 1)
    m_obs_error       = errstatidx( 2)
    m_repres_error    = errstatidx( 3)
    m_pers_error      = errstatidx( 4)
    m_fg_error        = errstatidx( 5)

!-- Get ODBtable components indices for sat

    satname=' '
    satname(1)='satid'
    satname(2)='linkoffset(reo3)'
    satname(3)='linkoffset(satob)'
    satname(4)='linkoffset(scatt)'
    satname(5)='linkoffset(ssmi)'
    satname(6)='linkoffset(atovs)'
    satname(7)='linkoffset(rtovs)'
    satname(8)='linkoffset(satem)'


    rc = ODB_varindex(h, '@sat', satname(1:satlen), satidx(1:satlen))

    k_satid      =satidx(1)
    k_reo3       =satidx(2)
    k_satob      =satidx(3)
    k_scatt      =satidx(4)
    k_ssmi       =satidx(5)
    k_atovs      =satidx(6)
    k_rtovs      =satidx(7)
    k_satem      =satidx(8)

!-- Get ODBtable components for rtovs

    rtovsname=' '
    rtovsname( 1)='solar_elevation'
    rtovsname( 2)='numchan'
    rtovsname( 3)='dataproc'
    rtovsname( 4)='loc_counter'
    rtovsname( 5)='vertsign_1'
    rtovsname( 6)='vertsign_2'
    rtovsname( 7)='vertsign_3'
    rtovsname( 8)='vertsign_4'
    rtovsname( 9)='ozone'
    rtovsname(10)='press_1'
    rtovsname(11)='press_2'
    rtovsname(12)='cloud_cover'
    rtovsname(13)='landsea'
    rtovsname(14)='landsurf_height'
    rtovsname(15)='skintemp'


    rc = ODB_varindex(h, '@rtovs', rtovsname(1:rtovslen), rtovsidx(1:rtovslen))

    idx_rtovs%l_solar_elevation = rtovsidx( 1)
    idx_rtovs%l_numchan         = rtovsidx( 2)
    idx_rtovs%l_dataproc        = rtovsidx( 3)
    idx_rtovs%l_loc_counter     = rtovsidx( 4)
    idx_rtovs%l_vertsign_1      = rtovsidx( 5)
    idx_rtovs%l_vertsign_2      = rtovsidx( 6)
    idx_rtovs%l_vertsign_3      = rtovsidx( 7)
    idx_rtovs%l_vertsign_4      = rtovsidx( 8)
    idx_rtovs%l_ozone           = rtovsidx( 9)
    idx_rtovs%l_press_1         = rtovsidx( 10)
    idx_rtovs%l_press_2         = rtovsidx( 11)
    idx_rtovs%l_cloud_cover     = rtovsidx( 12)
    idx_rtovs%l_landsea         = rtovsidx( 13)
    idx_rtovs%l_landsurf_height = rtovsidx( 14)
    idx_rtovs%l_skintemp        = rtovsidx( 15)

!-- Get ODBtable components for atovs

    atovsname=' '
    atovsname( 1)='scanline'
    atovsname( 2)='fov'
    atovsname( 3)='station_height'
    atovsname( 4)='zenith'
    atovsname( 5)='bearing_azimuth'
    atovsname( 6)='solar_zenith'
    atovsname( 7)='solar_azimuth'

    rc = ODB_varindex(h, '@atovs', atovsname(1:atovslen), atovsidx(1:atovslen))

    idx_atovs%l_scanline       = atovsidx( 1)
    idx_atovs%l_fov            = atovsidx( 2)
    idx_atovs%l_station_height = atovsidx( 3)
    idx_atovs%l_zenith         = atovsidx( 4)
    idx_atovs%l_bearing_azimuth= atovsidx( 5)
    idx_atovs%l_solar_zenith   = atovsidx( 6)
    idx_atovs%l_solar_azimuth  = atovsidx( 7)


!-- Get ODBtable components for ssmi

    ssminame=' '
    ssminame( 1)='orbit'
    ssminame( 2)='scanline'
    ssminame( 3)='scanpos'
    ssminame( 4)='typesurf'
    ssminame( 5)='vertsign'
    ssminame( 6)='zenith'
    ssminame( 7)='lat_1'
    ssminame( 8)='lat_2'
    ssminame( 9)='lat_3'
    ssminame(10)='lon_1'
    ssminame(11)='lon_2'
    ssminame(12)='lon_3'
    ssminame(13)='timequal_1'
    ssminame(14)='timequal_2'
    ssminame(15)='timequal_3'
    ssminame(16)='date_1'
    ssminame(17)='date_2'
    ssminame(18)='date_3'
    ssminame(19)='time_1'
    ssminame(20)='time_2'
    ssminame(21)='time_3'
    ssminame(22)='surftype_1'
    ssminame(23)='surftype_2'
    ssminame(24)='surftype_3'
    ssminame(25)='vertsign_1'
    ssminame(26)='vertsign_2'
    ssminame(27)='vertsign_3'
    ssminame(28)='temp1_1'
    ssminame(29)='temp1_2'
    ssminame(30)='temp1_3'
    ssminame(31)='temp2_1'
    ssminame(32)='temp2_2'
    ssminame(33)='temp2_3'
    ssminame(34)='surftype'

    rc = ODB_varindex(h, '@ssmi', ssminame(1:ssmilen), ssmiidx(1:ssmilen))

    idx_ssmi%l_orbit      = ssmiidx( 1)
    idx_ssmi%l_scanline   = ssmiidx( 2)
    idx_ssmi%l_scanpos    = ssmiidx( 3)
    idx_ssmi%l_typesurf   = ssmiidx( 4)
    idx_ssmi%l_vertsign   = ssmiidx( 5)
    idx_ssmi%l_zenith     = ssmiidx( 6)
    idx_ssmi%l_lat_1      = ssmiidx( 7)
    idx_ssmi%l_lat_2      = ssmiidx( 8)
    idx_ssmi%l_lat_3      = ssmiidx( 9)
    idx_ssmi%l_lon_1      = ssmiidx( 10)
    idx_ssmi%l_lon_2      = ssmiidx( 11)
    idx_ssmi%l_lon_3      = ssmiidx( 12)
    idx_ssmi%l_timequal_1 = ssmiidx( 13)
    idx_ssmi%l_timequal_2 = ssmiidx( 14)
    idx_ssmi%l_timequal_3 = ssmiidx( 15)
    idx_ssmi%l_date_1     = ssmiidx( 16)
    idx_ssmi%l_date_2     = ssmiidx( 17)
    idx_ssmi%l_date_3     = ssmiidx( 18)
    idx_ssmi%l_time_1     = ssmiidx( 19)
    idx_ssmi%l_time_2     = ssmiidx( 20)
    idx_ssmi%l_time_3     = ssmiidx( 21)
    idx_ssmi%l_surftype_1 = ssmiidx( 22)
    idx_ssmi%l_surftype_2 = ssmiidx( 23)
    idx_ssmi%l_surftype_3 = ssmiidx( 24)
    idx_ssmi%l_vertsign_1 = ssmiidx( 25)
    idx_ssmi%l_vertsign_2 = ssmiidx( 26)
    idx_ssmi%l_vertsign_3 = ssmiidx( 27)
    idx_ssmi%l_temp1_1    = ssmiidx( 28)
    idx_ssmi%l_temp1_2    = ssmiidx( 29)
    idx_ssmi%l_temp1_3    = ssmiidx( 30)
    idx_ssmi%l_temp2_1    = ssmiidx( 31)
    idx_ssmi%l_temp2_2    = ssmiidx( 32)
    idx_ssmi%l_temp2_3    = ssmiidx( 33)
    idx_ssmi%l_surftype   = ssmiidx( 34)

!   Get ODBtable component indices for satob

    satobname=' '
    satobname(1)='comp_method'
    satobname(2)='instdata'
    satobname(3)='dataproc'
    satobname(4)='QI_1'
    satobname(5)='QI_2'
    satobname(6)='QI_3'
    satobname(7)='segment_size_x'
    satobname(8)='segment_size_y'
    satobname(9)='zenith'
    satobname(10)='tb'

    rc = ODB_varindex(h, '@satob', satobname(1:satoblen), satobidx(1:satoblen))

    idx_satob%l_comp_method   = satobidx(1)
    idx_satob%l_instdata      = satobidx(2)
    idx_satob%l_dataproc      = satobidx(3)
    idx_satob%l_QI_1          = satobidx(4)
    idx_satob%l_QI_2          = satobidx(5)
    idx_satob%l_QI_3          = satobidx(6)
    idx_satob%l_segment_size_x = satobidx(7)
    idx_satob%l_segment_size_y = satobidx(8)
    idx_satob%l_zenith        = satobidx(9)
    idx_satob%l_tb            = satobidx(10)


!-- Get ODBtable components for satem

    satemname=' '
    satemname( 1)='instdata'
    satemname( 2)='dataproc'

    rc = ODB_varindex(h, '@satem', satemname(1:satemlen), satemidx(1:satemlen))

    idx_satem%n_instdata = satemidx( 1)
    idx_satem%n_dataproc = satemidx( 2)


!-- Get ODBtable components for scatt

    scattname=' '
    scattname( 1)='track'
    scattname( 2)='cellno'
    scattname( 3)='prodflag'
    scattname( 4)='linkoffset(scatt_body)'
    scattname( 5)='uwi_esa_1'
    scattname( 6)='uwi_esa_2'


    rc = ODB_varindex(h, '@scatt', scattname(1:scattlen), scattidx(1:scattlen))

    idx_scatt%l_track      = scattidx( 1)
    idx_scatt%l_cellno     = scattidx( 2)
    idx_scatt%l_prodflag   = scattidx( 3)
    idx_scatt%l_scatt_body = scattidx( 4)
    idx_scatt%l_uwi_esa_1  = scattidx( 5)
    idx_scatt%l_uwi_esa_2  = scattidx( 6)


!-- Get ODBtable components for scatt_body

    scatt_bodyname=' '
    scatt_bodyname( 1)='azimuth'
    scatt_bodyname( 2)='incidence'
    scatt_bodyname( 3)='kp'
    scatt_bodyname( 4)='invresid_1'
    scatt_bodyname( 5)='invresid_2'
    scatt_bodyname( 6)='dirskill'
    scatt_bodyname( 7)='mpc'
    scatt_bodyname( 8)='wvc_qf'
    scatt_bodyname( 9)='nretr_amb'

    rc = ODB_varindex(h, '@scatt_body', scatt_bodyname(1:scatt_bodylen), scatt_bodyidx(1:scatt_bodylen))

    idx_scatt_body%m_azimuth    = scatt_bodyidx( 1)
    idx_scatt_body%m_incidence  = scatt_bodyidx( 2)
    idx_scatt_body%m_kp         = scatt_bodyidx( 3)
    idx_scatt_body%m_invresid_1 = scatt_bodyidx( 4)
    idx_scatt_body%m_invresid_2 = scatt_bodyidx( 5)
    idx_scatt_body%m_dirskill   = scatt_bodyidx( 6)
    idx_scatt_body%m_mpc        = scatt_bodyidx( 7)
    idx_scatt_body%m_wvc_qf     = scatt_bodyidx( 8)
    idx_scatt_body%m_nretr_amb  = scatt_bodyidx( 9)

!-- Get ODBtable components for reo3

    reo3name=' '
    reo3name( 1)='instrument_type'
    reo3name( 2)='product_type'
    reo3name( 3)='lat_fovcorner_1'
    reo3name( 4)='lat_fovcorner_2'
    reo3name( 5)='lat_fovcorner_3'
    reo3name( 6)='lat_fovcorner_4'
    reo3name( 7)='lon_fovcorner_1'
    reo3name( 8)='lon_fovcorner_2'
    reo3name( 9)='lon_fovcorner_3'
    reo3name(10)='lon_fovcorner_4'
    reo3name(11)='solar_elevation'
    reo3name(12)='fov'
    reo3name(13)='cloud_cover'
    reo3name(14)='cloud_top_press'
    reo3name(15)='quality_retrieval'
    reo3name(16)='number_layers'


    rc = ODB_varindex(h, '@reo3', reo3name(1:reo3len), reo3idx(1:reo3len))

    idx_reo3%l_instrument_type      = reo3idx( 1)
    idx_reo3%l_product_type         = reo3idx( 2)
    idx_reo3%l_lat_fovcorner_1      = reo3idx( 3)
    idx_reo3%l_lat_fovcorner_2      = reo3idx( 4)
    idx_reo3%l_lat_fovcorner_3      = reo3idx( 5)
    idx_reo3%l_lat_fovcorner_4      = reo3idx( 6)
    idx_reo3%l_lon_fovcorner_1      = reo3idx( 7)
    idx_reo3%l_lon_fovcorner_2      = reo3idx( 8)
    idx_reo3%l_lon_fovcorner_3      = reo3idx( 9)
    idx_reo3%l_lon_fovcorner_4      = reo3idx( 10)
    idx_reo3%l_solar_elevation      = reo3idx( 11)
    idx_reo3%l_fov                  = reo3idx( 12)
    idx_reo3%l_cloud_cover          = reo3idx( 13)
    idx_reo3%l_cloud_top_press      = reo3idx( 14)
    idx_reo3%l_quality_retrieval    = reo3idx( 15)
    idx_reo3%l_number_layers        = reo3idx( 16)



end subroutine get_varindex
