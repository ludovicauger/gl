subroutine get_varindex(h)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *get_varindex*


!     Purpose.
!     --------




!**   Interface.
!     ----------


!     Method.
!     -------





!     Externals.
!     ----------



!     Reference.
!     ----------



!     Author.
!     -------

!          M. Dragosavac    *ECMWF*       


!     Modifications.
!     --------------

!          NONE.
!         2007-09-10 - K. Scipal - introduced ascat soil moisture & flags

!     2007-10-10  D. Tan        Naming consistency for aeolus_2b table
!     2008-09-17  D. Tan        Naming consistency for aeolus_1b table
!     2008-11-06  D. Tan        More aeolus_hdr and aeolus_1b entries
!
!---------------------------------------------------------------------------

USE odb_module
USE init_module
USE varindex_module

implicit none

INTEGER(KIND=JPIM), intent(in)  :: h

INTEGER(KIND=JPIM)              :: i, ii
INTEGER(KIND=JPIM)              :: rc
CHARACTER(LEN=4)                :: c_up_no
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!   !-- Get ODBtable components indices for hdr

IF (LHOOK) CALL DR_HOOK('GET_VARINDEX',0,ZHOOK_HANDLE)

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
hdrname(27)='satem_instdata'
hdrname(28)='satem_dataproc'
hdrname(29)='retrtype'
hdrname(30)='radcurv'
hdrname(31)='limb_azimuth'
hdrname(32)='undulation'
hdrname(33)='event1'
hdrname(34)='blacklist'
hdrname(35)='event2'
hdrname(36)='status'
hdrname(37)='sat_zenith'
hdrname(38)='sat_azimuth'
hdrname(39)='sun_zenith'
hdrname(40)='sun_azimuth'
hdrname(41)='retrsource'

ii=41
do i=1,number_of_updates
 c_up_no=' '
 write(c_up_no,'(i4)') i
 ii=ii+1
 hdrname(ii)='LINKOFFSET(update_'//trim(adjustl(c_up_no))//')'
end do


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
i_satem_instdata= hdridx(27)
i_satem_dataproc= hdridx(28)
i_retrtype      = hdridx(29)
i_radcurv       = hdridx(30)
i_limb_azimuth  = hdridx(31)
i_undulation    = hdridx(32)
i_event1        = hdridx(33)
i_blacklist     = hdridx(34)
i_event2        = hdridx(35)
i_status        = hdridx(36)
i_sat_zenith    = hdridx(37)
i_sat_azimuth   = hdridx(38)
i_sun_zenith    = hdridx(39)
i_sun_azimuth   = hdridx(40)
i_retrsource      = hdridx(41)

ii=41
do i=1,number_of_updates
ii=ii+1
im_update(i)=hdridx(ii)
end do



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
bodyname(12)='aux_1'
bodyname(13)='event2'
bodyname(14)='ppcode'
bodyname(15)='level'
bodyname(16)='an_depar'
bodyname(17)='fg_depar'
bodyname(18)='fg_check_1'
bodyname(19)='fg_check_2'
bodyname(20)='biascorr'
bodyname(21)='nlayer'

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
j_aux_1      =bodyidx(12)
j_event2     =bodyidx(13)
j_ppcode     =bodyidx(14)
j_level      =bodyidx(15)
j_an_depar   =bodyidx(16)
j_fg_depar   =bodyidx(17)
j_fg_check_1 =bodyidx(18)
j_fg_check_2 =bodyidx(19)
j_biascorr   =bodyidx(20)
j_nlayer     =bodyidx(21)

!-- Get ODBtable components for errstat

errstatname=' '
errstatname( 1)='final_obs_error'
errstatname( 2)='obs_error'
errstatname( 3)='repres_error'
errstatname( 4)='pers_error'
errstatname( 5)='fg_error'
errstatname( 6)='obs_ak_error'

rc = ODB_varindex(h, '@errstat', errstatname(1:errstatlen), errstatidx(1:errstatlen))

m_final_obs_error = errstatidx( 1)
m_obs_error       = errstatidx( 2)
m_repres_error    = errstatidx( 3)
m_pers_error      = errstatidx( 4)
m_fg_error        = errstatidx( 5)
m_obs_ak_error    = errstatidx( 6)

!-- Get ODBtable components for update

updatename=' '
do i=1,number_of_updates
 c_up_no=' '
 write(c_up_no,'(i4)') i
 updatename(1,i)='initial@update_'//trim(adjustl(c_up_no))
 updatename(2,i)='hires@update_'//trim(adjustl(c_up_no))
 updatename(3,i)='lores@update_'//trim(adjustl(c_up_no))
 updatename(4,i)='final@update_'//trim(adjustl(c_up_no))
 rc = ODB_varindex(h, '@update_'//trim(adjustl(c_up_no)),updatename(1:updatelen,i),updateidx(1:updatelen,i))
 m_update(1,i)=updateidx(1,i)
 m_update(2,i)=updateidx(2,i)
 m_update(3,i)=updateidx(3,i)
 m_update(4,i)=updateidx(4,i)
end do

!-- Get ODBtable components indices for sat

satname=' '
satname(1)='satid'
satname(2)='linkoffset(reo3)'
satname(3)='linkoffset(satob)'
satname(4)='linkoffset(scatt)'
satname(5)='linkoffset(ssmi)'
satname(6)='linkoffset(atovs)'
satname(7)='linkoffset(aeolus_hdr)'
satname(8)='gen_centre'
satname(9)='gen_subcentre'
satname(10)='datastream'


rc = ODB_varindex(h, '@sat', satname(1:satlen), satidx(1:satlen))

k_satid      =satidx(1)
k_reo3       =satidx(2)
k_satob      =satidx(3)
k_scatt      =satidx(4)
k_ssmi       =satidx(5)
k_atovs      =satidx(6)
k_aeolus_hdr =satidx(7)
k_gen_centre =satidx(8)
k_gen_subcentre=satidx(9)
k_datastream = satidx(10)




!-- Get ODBtable components for atovs

atovsname=' '
atovsname( 1)='scanline'
atovsname( 2)='fov'
atovsname( 3)='station_height'
atovsname( 4)='zenith'
atovsname( 5)='bearing_azimuth'
atovsname( 6)='solar_zenith'
atovsname( 7)='solar_azimuth'
atovsname( 8)='cldcover'
atovsname( 9)='provider_qc'
atovsname(10)='avhrr_max_cluster'
atovsname(11)='avhrr_mean_ir'
atovsname(12)='avhrr_stddev_ir'
atovsname(13)='avhrr_mean_vis'
atovsname(14)='avhrr_stddev_vis'
atovsname(15)='avhrr_coldest_cluster_ir'
atovsname(16)='avhrr_warmest_cluster_ir'
atovsname(17)='avhrr_largest_cluster_ir'
atovsname(18)='avhrr_num_clusters'
! DJS merge conflict
#ifdef BOM
atovsname(19) = 'landsea'
atovsname(20) = 'landsurf_height'
atovsname(21) = 'scanline_status'
atovsname(22) = 'water_fraction'
atovsname(23) = 'land_type'
atovsname(24) = 'land_fraction'
#endif

rc = ODB_varindex(h, '@atovs', atovsname(1:atovslen), atovsidx(1:atovslen))

idx_atovs%l_scanline       = atovsidx( 1)
idx_atovs%l_fov            = atovsidx( 2)
idx_atovs%l_station_height = atovsidx( 3)
idx_atovs%l_zenith         = atovsidx( 4)
idx_atovs%l_bearing_azimuth= atovsidx( 5)
idx_atovs%l_solar_zenith   = atovsidx( 6)
idx_atovs%l_solar_azimuth  = atovsidx( 7)
idx_atovs%l_cldcover       = atovsidx( 8)
idx_atovs%l_provider_qc    = atovsidx( 9)
idx_atovs%l_avhrr_max_cluster = atovsidx(10)
idx_atovs%l_avhrr_mean_ir     = atovsidx(11)
idx_atovs%l_avhrr_stddev_ir   = atovsidx(12)
idx_atovs%l_avhrr_mean_vis    = atovsidx(13)
idx_atovs%l_avhrr_stddev_vis  = atovsidx(14)
idx_atovs%l_avhrr_coldest_cluster_ir  = atovsidx(15)
idx_atovs%l_avhrr_warmest_cluster_ir  = atovsidx(16)
idx_atovs%l_avhrr_largest_cluster_ir  = atovsidx(17)
idx_atovs%l_avhrr_num_clusters = atovsidx(18)
! DJS merge conflict
#ifdef BOM
idx_atovs%l_landsea        = atovsidx(19)
idx_atovs%l_landsurf_height= atovsidx(20)
idx_atovs%l_scanline_status= atovsidx(21)
idx_atovs%l_water_fraction = atovsidx(22)
idx_atovs%l_land_type      = atovsidx(23)
idx_atovs%l_land_fraction  = atovsidx(24)
#endif

!-- Get ODBtable components for ssmi

ssminame=' '
ssminame( 1)='orbit'
ssminame( 2)='scanline'
ssminame( 3)='scanpos'
ssminame( 4)='typesurf'
ssminame( 5)='vertsign'
ssminame( 6)='zenith'

rc = ODB_varindex(h, '@ssmi', ssminame(1:ssmilen), ssmiidx(1:ssmilen))

idx_ssmi%l_orbit      = ssmiidx( 1)
idx_ssmi%l_scanline   = ssmiidx( 2)
idx_ssmi%l_scanpos    = ssmiidx( 3)
idx_ssmi%l_typesurf   = ssmiidx( 4)
idx_ssmi%l_vertsign   = ssmiidx( 5)
idx_ssmi%l_zenith     = ssmiidx( 6)
idx_ssmi%l_azimuth    = ssmiidx( 7)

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
satobname(11)='chan_freq'
#ifdef BOM
satobname(12) = 'ht_assgn_mthd'
satobname(13) = 'p_best'
satobname(14) = 'dd_best'
satobname(15) = 'ff_best'
#endif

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
idx_satob%l_chan_freq     = satobidx(11)
#ifdef BOM
idx_satob%l_ht_assgn_mthd = satobidx(12)
idx_satob%l_p_best        = satobidx(13)
idx_satob%l_dd_best       = satobidx(14)
idx_satob%l_ff_best       = satobidx(15)
#endif

!-- Get ODBtable components for scatt

scattname=' '
scattname( 1)='cellno'
scattname( 2)='nretr_amb'
scattname( 3)='prodflag'
scattname( 4)='linkoffset(scatt_body)'
scattname( 5)='wvc_qf'

rc = ODB_varindex(h, '@scatt', scattname(1:scattlen), scattidx(1:scattlen))

idx_scatt%l_cellno     = scattidx( 1)
idx_scatt%l_nretr_amb  = scattidx( 2)
idx_scatt%l_prodflag   = scattidx( 3)
idx_scatt%l_scatt_body = scattidx( 4)
idx_scatt%l_wvc_qf     = scattidx( 5)

!-- Get ODBtable components for scatt_body

scatt_bodyname=' '
scatt_bodyname( 1)='azimuth'
scatt_bodyname( 2)='incidence'
scatt_bodyname( 3)='kp'
scatt_bodyname( 4)='invresid'
scatt_bodyname( 5)='dirskill'
scatt_bodyname( 6)='mpc'
scatt_bodyname( 7)='kp_qf'
scatt_bodyname( 8)='sigma0_qf'
scatt_bodyname( 9)='sigma0_sm'
scatt_bodyname(10)='soilmoist_sd'
scatt_bodyname(11)='soilmoist_cf'
scatt_bodyname(12)='soilmoist_pf'
scatt_bodyname(13)='land_fraction'
#ifdef BOM
scatt_bodyname(14) = 'sel_wnd_indx'
scatt_bodyname(15) = 'prcp_prob'
#else
scatt_bodyname(14)='wetland_fraction'
scatt_bodyname(15)='topo_complex'
#endif

rc = ODB_varindex(h, '@scatt_body', scatt_bodyname(1:scatt_bodylen), scatt_bodyidx(1:scatt_bodylen))

idx_scatt_body%m_azimuth    = scatt_bodyidx( 1)
idx_scatt_body%m_incidence  = scatt_bodyidx( 2)
idx_scatt_body%m_kp         = scatt_bodyidx( 3)
idx_scatt_body%m_invresid   = scatt_bodyidx( 4)
idx_scatt_body%m_dirskill   = scatt_bodyidx( 5)
idx_scatt_body%m_mpc        = scatt_bodyidx( 6)
idx_scatt_body%m_kp_qf      = scatt_bodyidx( 7)
idx_scatt_body%m_sigma0_qf  = scatt_bodyidx( 8)
idx_scatt_body%m_sigma0_sm  = scatt_bodyidx( 9)
idx_scatt_body%m_soilmoist_sd=scatt_bodyidx(10)
idx_scatt_body%m_soilmoist_cf=scatt_bodyidx(11)
idx_scatt_body%m_soilmoist_pf=scatt_bodyidx(12)
idx_scatt_body%m_land_fraction=scatt_bodyidx(13)
#ifdef BOM
idx_scatt_body%m_sel_wnd_indx = scatt_bodyidx(14)
idx_scatt_body%m_prcp_prob    = scatt_bodyidx(15)
#else
idx_scatt_body%m_wetland_fraction=scatt_bodyidx(14)
idx_scatt_body%m_topo_complex=scatt_bodyidx(15)
#endif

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
reo3name(17)='linkoffset(reo3_body)'
reo3name(18)='solar_zenith'
reo3name(19)='solar_azimuth'
reo3name(20)='satellite_zenith'
reo3name(21)='satellite_azimuth'
reo3name(22)='snow_ice_indicator'
reo3name(23)='surface_type_indicator'
reo3name(24)='methane_correction'
reo3name(25)='surface_height'

rc = ODB_varindex(h, '@reo3', reo3name(1:reo3len), reo3idx(1:reo3len))

idx_reo3%l_instrument_type        = reo3idx( 1)
idx_reo3%l_product_type           = reo3idx( 2)
idx_reo3%l_lat_fovcorner_1        = reo3idx( 3)
idx_reo3%l_lat_fovcorner_2        = reo3idx( 4)
idx_reo3%l_lat_fovcorner_3        = reo3idx( 5)
idx_reo3%l_lat_fovcorner_4        = reo3idx( 6)
idx_reo3%l_lon_fovcorner_1        = reo3idx( 7)
idx_reo3%l_lon_fovcorner_2        = reo3idx( 8)
idx_reo3%l_lon_fovcorner_3        = reo3idx( 9)
idx_reo3%l_lon_fovcorner_4        = reo3idx( 10)
idx_reo3%l_solar_elevation        = reo3idx( 11)
idx_reo3%l_fov                    = reo3idx( 12)
idx_reo3%l_cloud_cover            = reo3idx( 13)
idx_reo3%l_cloud_top_press        = reo3idx( 14)
idx_reo3%l_quality_retrieval      = reo3idx( 15)
idx_reo3%l_number_layers          = reo3idx( 16)
idx_reo3%l_reo3_body              = reo3idx( 17)
idx_reo3%l_solar_zenith           = reo3idx( 18)
idx_reo3%l_solar_azimuth          = reo3idx( 19)
idx_reo3%l_satellite_zenith       = reo3idx( 20)
idx_reo3%l_satellite_azimuth      = reo3idx( 21)
idx_reo3%l_snow_ice_indicator     = reo3idx( 22)
idx_reo3%l_surface_type_indicator = reo3idx( 23)
idx_reo3%l_methane_correction     = reo3idx( 24)
idx_reo3%l_surface_height         = reo3idx( 25)

!-- Get ODBtable components for reo3_body

reo3_bodyname=' '
reo3_bodyname( 1)='nak'
do i = 1, reo3_max_nak
   c_up_no=' '
   write(c_up_no,'(i4)') i
   reo3_bodyname(i+1)='wak_'//trim(adjustl(c_up_no))
   reo3_bodyname(i+1+reo3_max_nak)='pak_'//trim(adjustl(c_up_no))
   reo3_bodyname(i+1+2*reo3_max_nak)='apak_'//trim(adjustl(c_up_no))
end do
rc = ODB_varindex(h, '@reo3_body', reo3_bodyname(1:reo3_bodylen), reo3_bodyidx(1:reo3_bodylen))
idx_reo3_body%m_nak    = reo3_bodyidx( 1)
do i = 1, reo3_max_nak
   idx_reo3_body%m_wak(i) = reo3_bodyidx(i+1)
   idx_reo3_body%m_pak(i) = reo3_bodyidx(i+1+reo3_max_nak)
   idx_reo3_body%m_apak(i) = reo3_bodyidx(i+1+2*reo3_max_nak)
end do

!-- Get ODBtable components for aeolus_hdr

aeolus_hdr_name=' '
aeolus_hdr_name( 1)='aeolus_hdrflag'
aeolus_hdr_name( 2)='linkoffset(aeolus_1b)'
aeolus_hdr_name( 3)='linkoffset(aeolus_auxmet)'
aeolus_hdr_name( 4)='linkoffset(aeolus_2b)'
aeolus_hdr_name( 5)='linkoffset(aeolus_hdr_cal)'
aeolus_hdr_name( 6)='productname_1'
aeolus_hdr_name( 7)='geoid_seprtn'

aeolus_hdr_name( 8)='mie_gwdhls'
aeolus_hdr_name( 9)='mie_gwdhlswt'
aeolus_hdr_name(10)='ray_gwdhls'
aeolus_hdr_name(11)='ray_gwdhlswt'

aeolus_hdr_name(12)='laser_wavlen'
aeolus_hdr_name(13)='mie_errquant_1'
aeolus_hdr_name(14)='ray_errquant_1'
aeolus_hdr_name(15)='tripod_corrn_1'

aeolus_hdr_name(16)='mie_calib_valid'

aeolus_hdr_name(17)='mie_msmnsens'
aeolus_hdr_name(18)='mie_mszrfreq'
aeolus_hdr_name(19)='mie_msrspesd'
aeolus_hdr_name(20)='mie_rpmnsens'

aeolus_hdr_name(21)='ray_calib_valid'

aeolus_hdr_name(22)='ray_msmnsens'
aeolus_hdr_name(23)='ray_mszrfreq'
aeolus_hdr_name(24)='ray_msrspesd'
aeolus_hdr_name(25)='ray_rpmnsens'

aeolus_hdr_name(26)='dem_int_lat'
aeolus_hdr_name(27)='dem_int_lon'
aeolus_hdr_name(28)='dem_int_alt'


rc = ODB_varindex(h, '@aeolus_hdr', aeolus_hdr_name(1:aeolus_hdr_len), aeolus_hdr_idx(1:aeolus_hdr_len))

idx_aeolus_hdr%l_hdrflag          = aeolus_hdr_idx( 1)
idx_aeolus_hdr%l_aeolus_1b        = aeolus_hdr_idx( 2)
idx_aeolus_hdr%l_aeolus_auxmet    = aeolus_hdr_idx( 3)
idx_aeolus_hdr%l_aeolus_2b        = aeolus_hdr_idx( 4)
idx_aeolus_hdr%l_aeolus_hdr_cal = aeolus_hdr_idx( 5)
idx_aeolus_hdr%l_productname_1    = aeolus_hdr_idx( 6)
idx_aeolus_hdr%l_geoid_seprtn   = aeolus_hdr_idx( 7)

idx_aeolus_hdr%l_mie_gwdhls     = aeolus_hdr_idx( 8)
idx_aeolus_hdr%l_mie_gwdhlswt   = aeolus_hdr_idx( 9)
idx_aeolus_hdr%l_ray_gwdhls     = aeolus_hdr_idx(10)
idx_aeolus_hdr%l_ray_gwdhlswt   = aeolus_hdr_idx(11)

idx_aeolus_hdr%l_laser_wavlen   = aeolus_hdr_idx(12)
idx_aeolus_hdr%l_mie_ErrQuant_1 = aeolus_hdr_idx(13)
idx_aeolus_hdr%l_ray_ErrQuant_1 = aeolus_hdr_idx(14)
idx_aeolus_hdr%l_tripod_corrn_1 = aeolus_hdr_idx(15)

idx_aeolus_hdr%l_mie_calib_valid                  = aeolus_hdr_idx(16)

idx_aeolus_hdr%l_mie_msmnsens   = aeolus_hdr_idx(17)
idx_aeolus_hdr%l_mie_mszrfreq   = aeolus_hdr_idx(18)
idx_aeolus_hdr%l_mie_msrspesd   = aeolus_hdr_idx(19)
idx_aeolus_hdr%l_mie_rpmnsens   = aeolus_hdr_idx(20)

idx_aeolus_hdr%l_ray_calib_valid                  = aeolus_hdr_idx(21)

idx_aeolus_hdr%l_ray_msmnsens   = aeolus_hdr_idx(22)
idx_aeolus_hdr%l_ray_mszrfreq   = aeolus_hdr_idx(23)
idx_aeolus_hdr%l_ray_msrspesd   = aeolus_hdr_idx(24)
idx_aeolus_hdr%l_ray_rpmnsens   = aeolus_hdr_idx(25)

idx_aeolus_hdr%l_dem_int_lat   = aeolus_hdr_idx(26)
idx_aeolus_hdr%l_dem_int_lon   = aeolus_hdr_idx(27)
idx_aeolus_hdr%l_dem_int_alt   = aeolus_hdr_idx(28)

!-- Get ODBtable components for aeolus_hdr_cal

aeolus_hdr_cal_name=' '
aeolus_hdr_cal_name( 1)='calib_stepno'

aeolus_hdr_cal_name( 2)='mie_frequency_offset'
aeolus_hdr_cal_name( 3)='mie_meas_response'
aeolus_hdr_cal_name( 4)='mie_meas_response_err'
aeolus_hdr_cal_name( 5)='mie_ref_pulse_response'
aeolus_hdr_cal_name( 6)='mie_ref_pulse_response_err'

aeolus_hdr_cal_name( 7)='ray_frequency_offset'
aeolus_hdr_cal_name( 8)='ray_meas_response'
aeolus_hdr_cal_name( 9)='ray_meas_response_err'
aeolus_hdr_cal_name(10)='ray_ref_pulse_response'
aeolus_hdr_cal_name(11)='ray_ref_pulse_response_err'


rc = ODB_varindex(h, '@aeolus_hdr_cal', &
     & aeolus_hdr_cal_name(1:aeolus_hdr_cal_len), aeolus_hdr_cal_idx(1:aeolus_hdr_cal_len))

idx_aeolus_hdr_cal%l_calib_stepno                   = aeolus_hdr_cal_idx( 1)

idx_aeolus_hdr_cal%l_mie_frequency_offset           = aeolus_hdr_cal_idx( 2)
idx_aeolus_hdr_cal%l_mie_meas_response              = aeolus_hdr_cal_idx( 3)
idx_aeolus_hdr_cal%l_mie_meas_response_err          = aeolus_hdr_cal_idx( 4)
idx_aeolus_hdr_cal%l_mie_ref_pulse_response         = aeolus_hdr_cal_idx( 5)
idx_aeolus_hdr_cal%l_mie_ref_pulse_response_err     = aeolus_hdr_cal_idx( 6)

idx_aeolus_hdr_cal%l_ray_frequency_offset           = aeolus_hdr_cal_idx( 7)
idx_aeolus_hdr_cal%l_ray_meas_response              = aeolus_hdr_cal_idx( 8)
idx_aeolus_hdr_cal%l_ray_meas_response_err          = aeolus_hdr_cal_idx( 9)
idx_aeolus_hdr_cal%l_ray_ref_pulse_response         = aeolus_hdr_cal_idx(10)
idx_aeolus_hdr_cal%l_ray_ref_pulse_response_err     = aeolus_hdr_cal_idx(11)

!-- Get ODBtable components for aeolus_1b

aeolus_1b_name=' '
aeolus_1b_name( 1)='azimuth'
aeolus_1b_name( 2)='channel'
aeolus_1b_name( 3)='aeolus_bin1b'
aeolus_1b_name( 4)='aeolus_meas'
aeolus_1b_name( 5)='lat'
aeolus_1b_name( 6)='lon'
aeolus_1b_name( 7)='altitude'

aeolus_1b_name( 8)='aocs_los_veloc'
aeolus_1b_name( 9)='scat_ratio'

aeolus_1b_name(10)='mie_ref_pulse_1'
aeolus_1b_name(11)='raya_refpulse'
aeolus_1b_name(12)='rayb_refpulse'
aeolus_1b_name(13)='mie_meas_data_1'

aeolus_1b_name(14)='mie_usefulsig'
aeolus_1b_name(15)='raya_usefulsig'
aeolus_1b_name(16)='rayb_usefulsig'

aeolus_1b_name(17)='msbininvalid'
aeolus_1b_name(18)='mie_snr'
aeolus_1b_name(19)='raya_snr'
aeolus_1b_name(20)='rayb_snr'

rc = ODB_varindex(h, '@aeolus_1b', aeolus_1b_name(1:aeolus_1b_len), aeolus_1b_idx(1:aeolus_1b_len))

idx_aeolus_1b%m_azimuth         = aeolus_1b_idx( 1)
idx_aeolus_1b%m_channel         = aeolus_1b_idx( 2)
idx_aeolus_1b%m_aeolus_bin1b    = aeolus_1b_idx( 3)
idx_aeolus_1b%m_aeolus_meas     = aeolus_1b_idx( 4)
idx_aeolus_1b%m_lat             = aeolus_1b_idx( 5)
idx_aeolus_1b%m_lon             = aeolus_1b_idx( 6)
idx_aeolus_1b%m_altitude        = aeolus_1b_idx( 7)

idx_aeolus_1b%m_aocs_los_velocity   = aeolus_1b_idx( 8)
idx_aeolus_1b%m_scattering_ratio    = aeolus_1b_idx( 9)

idx_aeolus_1b%m_mie_ref_pulse_1     = aeolus_1b_idx(10)
idx_aeolus_1b%m_ray_a_ref_pulse     = aeolus_1b_idx(11)
idx_aeolus_1b%m_ray_b_ref_pulse     = aeolus_1b_idx(12)
idx_aeolus_1b%m_mie_meas_data_1     = aeolus_1b_idx(13)

idx_aeolus_1b%m_mie_useful_signal   = aeolus_1b_idx(14)
idx_aeolus_1b%m_ray_a_useful_signal = aeolus_1b_idx(15)
idx_aeolus_1b%m_ray_b_useful_signal = aeolus_1b_idx(16)

idx_aeolus_1b%m_msbininvalid        = aeolus_1b_idx(17)
idx_aeolus_1b%m_mie_snr             = aeolus_1b_idx(18)
idx_aeolus_1b%m_raya_snr            = aeolus_1b_idx(19)
idx_aeolus_1b%m_rayb_snr            = aeolus_1b_idx(20)

!-- Get ODBtable components for aeolus_auxmet

aeolus_auxmet_name=' '
aeolus_auxmet_name( 1)='lat'
aeolus_auxmet_name( 2)='lon'
aeolus_auxmet_name( 3)='lev'
aeolus_auxmet_name( 4)='ptop'
aeolus_auxmet_name( 5)='pnom'
aeolus_auxmet_name( 6)='ztop'
aeolus_auxmet_name( 7)='znom'
aeolus_auxmet_name( 8)='u'
aeolus_auxmet_name( 9)='v'
aeolus_auxmet_name(10)='t'
aeolus_auxmet_name(11)='rh'
aeolus_auxmet_name(12)='q'
aeolus_auxmet_name(13)='cc'
aeolus_auxmet_name(14)='clwc'
aeolus_auxmet_name(15)='ciwc'
aeolus_auxmet_name(16)='error_t'
aeolus_auxmet_name(17)='error_rh'
aeolus_auxmet_name(18)='error_p'

rc = ODB_varindex(h, '@aeolus_auxmet', aeolus_auxmet_name(1:aeolus_auxmet_len), aeolus_auxmet_idx(1:aeolus_auxmet_len))

idx_aeolus_auxmet%m_lat         = aeolus_auxmet_idx( 1)
idx_aeolus_auxmet%m_lon         = aeolus_auxmet_idx( 2)
idx_aeolus_auxmet%m_lev         = aeolus_auxmet_idx( 3)
idx_aeolus_auxmet%m_ptop        = aeolus_auxmet_idx( 4)
idx_aeolus_auxmet%m_pnom        = aeolus_auxmet_idx( 5)
idx_aeolus_auxmet%m_ztop        = aeolus_auxmet_idx( 6)
idx_aeolus_auxmet%m_znom        = aeolus_auxmet_idx( 7)
idx_aeolus_auxmet%m_u           = aeolus_auxmet_idx( 8)
idx_aeolus_auxmet%m_v           = aeolus_auxmet_idx( 9)
idx_aeolus_auxmet%m_t           = aeolus_auxmet_idx(10)
idx_aeolus_auxmet%m_rh          = aeolus_auxmet_idx(11)
idx_aeolus_auxmet%m_q           = aeolus_auxmet_idx(12)
idx_aeolus_auxmet%m_cc          = aeolus_auxmet_idx(13)
idx_aeolus_auxmet%m_clwc        = aeolus_auxmet_idx(14)
idx_aeolus_auxmet%m_ciwc        = aeolus_auxmet_idx(15)
idx_aeolus_auxmet%m_error_t     = aeolus_auxmet_idx(16)
idx_aeolus_auxmet%m_error_rh    = aeolus_auxmet_idx(17)
idx_aeolus_auxmet%m_error_p     = aeolus_auxmet_idx(18)

!-- Get ODBtable components for aeolus_2b

aeolus_2b_name=' '
aeolus_2b_name( 1)='azimuth'
aeolus_2b_name( 2)='channel'
aeolus_2b_name( 3)='bin2b'
aeolus_2b_name( 4)='hlos_method'
aeolus_2b_name( 5)='cog_lat'
aeolus_2b_name( 6)='cog_lon'
aeolus_2b_name( 7)='cog_zbase'
aeolus_2b_name( 8)='cog_ztop'
aeolus_2b_name( 9)='hlos'
aeolus_2b_name(10)='hlos_err'

rc = ODB_varindex(h, '@aeolus_2b', aeolus_2b_name(1:aeolus_2b_len), aeolus_2b_idx(1:aeolus_2b_len))

idx_aeolus_2b%m_azimuth         = aeolus_2b_idx( 1)
idx_aeolus_2b%m_channel         = aeolus_2b_idx( 2)
idx_aeolus_2b%m_bin2b           = aeolus_2b_idx( 3)
idx_aeolus_2b%m_hlos_method     = aeolus_2b_idx( 4)
idx_aeolus_2b%m_cog_lat         = aeolus_2b_idx( 5)
idx_aeolus_2b%m_cog_lon         = aeolus_2b_idx( 6)
idx_aeolus_2b%m_cog_zbase       = aeolus_2b_idx( 7)
idx_aeolus_2b%m_cog_ztop        = aeolus_2b_idx( 8)
idx_aeolus_2b%m_hlos            = aeolus_2b_idx( 9)
idx_aeolus_2b%m_hlos_err        = aeolus_2b_idx(10)


IF (LHOOK) CALL DR_HOOK('GET_VARINDEX',1,ZHOOK_HANDLE)

end subroutine get_varindex
