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

!          M. Dragosavac    *ECMWF*       2003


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
hdrname( 6)='report_rdbflag'
hdrname( 7)='lat'
hdrname( 8)='lon'
hdrname( 9)='numlev'
hdrname(10)='linkoffset(bufr)'
hdrname(11)='linkoffset(body)'
hdrname(12)='seqno'
hdrname(13)='subsetno'
hdrname(14)='stalt'
hdrname(15)='anemoht'
hdrname(16)='linkoffset(errstat)'
hdrname(17)='station_type'
hdrname(18)='baroht'
hdrname(19)='ident'  ! do not exist anymore...
hdrname(20)='linkoffset(sat)'
hdrname(21)='sensor'
hdrname(22)='sonde_type'
hdrname(23)='satellite_instrument'
hdrname(24)='report_description_1'
hdrname(25)='report_description_2'
hdrname(26)='satem_instdata'
hdrname(27)='satem_dataproc'
hdrname(28)='retrtype'
hdrname(29)='radcurv'
hdrname(30)='limb_azimuth'
hdrname(31)='undulation'
hdrname(32)='report_event1'
hdrname(33)='report_blacklist'
hdrname(34)='report_event2'
hdrname(35)='report_status'
hdrname(36)='distribtype'
hdrname(37)='groupid'
hdrname(38)='reportype'
hdrname(39)='obstype'
hdrname(40)='codetype'
hdrname(41)='flight_phase'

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
i_bufr          = hdridx(10)
i_body          = hdridx(11)
i_seqno         = hdridx(12)
i_subsetno      = hdridx(13)
i_stalt         = hdridx(14)
i_anemoht       = hdridx(15)
i_errstat       = hdridx(16)
i_station_type  = hdridx(17)
i_baroht        = hdridx(18)
i_ident         = hdridx(19) ! not used anymore...
i_sat           = hdridx(20)
i_sensor        = hdridx(21)
i_sonde_type    = hdridx(22)
i_satinst       = hdridx(23)
i_report_description_1  = hdridx(24)
i_report_description_2  = hdridx(25)
i_satem_instdata= hdridx(26)
i_satem_dataproc= hdridx(27)
i_retrtype      = hdridx(28)
i_radcurv       = hdridx(29)
i_limb_azimuth  = hdridx(30)
i_undulation    = hdridx(31)
i_event1        = hdridx(32)
i_blacklist     = hdridx(33)
i_event2        = hdridx(34)
i_status        = hdridx(35)
i_distribtype   = hdridx(36)
i_groupid       = hdridx(37)
i_reportype     = hdridx(38)
i_obstype       = hdridx(39)
i_codetype      = hdridx(40)
i_flight_phase  = hdridx(41)

ii=41
do i=1,number_of_updates
ii=ii+1
im_update(i)=hdridx(ii)
end do



!-- Get ODBtable components indices for body

bodyname=' '
bodyname( 1)='varno'
bodyname( 2)='vertco_type'
bodyname( 3)='datum_rdbflag'
bodyname( 4)='datum_anflag'
bodyname( 5)='datum_status'
bodyname( 6)='datum_event1'
bodyname( 7)='datum_blacklist'
bodyname( 8)='entryno'
bodyname( 9)='vertco_reference_1'
bodyname(10)='vertco_reference_2'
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
!updatename(1,i)='initial@update_'//trim(adjustl(c_up_no))
!updatename(2,i)='hires@update_'//trim(adjustl(c_up_no))
!updatename(3,i)='lores@update_'//trim(adjustl(c_up_no))
!updatename(4,i)='final@update_'//trim(adjustl(c_up_no))

 updatename(1,i)='initial'
 updatename(2,i)='hires'
 updatename(3,i)='lores'
 updatename(4,i)='final'

 rc = ODB_varindex(h, '@update_'//trim(adjustl(c_up_no)),updatename(1:updatelen,i),updateidx(1:updatelen,i))
 m_update(1,i)=updateidx(1,i)
 m_update(2,i)=updateidx(2,i)
 m_update(3,i)=updateidx(3,i)
 m_update(4,i)=updateidx(4,i)
end do

!-- Get ODBtable components indices for sat

satname=' '
satname(1)='satellite_identifier'
satname(2)='linkoffset(reo3)'
satname(3)='linkoffset(satob)'
satname(4)='linkoffset(scatt)'
satname(5)='linkoffset(ssmi)'
satname(6)='linkoffset(atovs)'
satname(7)='linkoffset(aeolus_hdr)'
satname(8)='linkoffset(smos)'
satname(9)='linkoffset(radiance)'
satname(10)='gen_centre'
satname(11)='gen_subcentre'
satname(12)='datastream'
satname(13)='solar_zenith'
satname(14)='solar_azimuth'
satname(15)='zenith'
satname(16)='azimuth'
satname(17)='satellite_instrument'


rc = ODB_varindex(h, '@sat', satname(1:satlen), satidx(1:satlen))

k_satid         = satidx(1)
k_reo3          = satidx(2)
k_satob         = satidx(3)
k_scatt         = satidx(4)
k_ssmi          = satidx(5)
k_atovs         = satidx(6)
k_aeolus_hdr    = satidx(7)
k_smos          = satidx(8)
k_rad           = satidx(9)
k_gen_centre    = satidx(10)
k_gen_subcentre = satidx(11)
k_datastream    = satidx(12)
k_solar_zenith  = satidx(13)
k_solar_azimuth = satidx(14)
k_zenith        = satidx(15)
k_azimuth       = satidx(16)
k_satinst       = satidx(17)




!-- Get ODBtable components for atovs

atovsname=' '
atovsname( 1)='cldcover'

rc = ODB_varindex(h, '@atovs', atovsname(1:atovslen), atovsidx(1:atovslen))

idx_atovs%l_cldcover       = atovsidx( 1)


!-- Get ODBtable components for radiance

radname=' '
radname( 1)='orbit'
radname( 2)='scanline'
radname( 3)='scanpos'
radname( 4)='typesurf'
radname( 5)='linkoffset(iasi)'

rc = ODB_varindex(h, '@radiance', radname(1:radlen), radidx(1:radlen))

idx_rad%r_orbit      = radidx( 1)
idx_rad%r_scanline   = radidx( 2)
idx_rad%r_scanpos    = radidx( 3)
idx_rad%r_typesurf   = radidx( 4)
idx_rad%r_iasi       = radidx( 5)

!   Get ODBtable component indices for iasi

iasiname=' '
iasiname( 1)='provider_qc'
iasiname( 2)='avhrr_max_cluster'
iasiname( 3)='avhrr_mean_ir'
iasiname( 4)='avhrr_stddev_ir'
iasiname( 5)='avhrr_mean_vis'
iasiname( 6)='avhrr_stddev_vis'
iasiname( 7)='avhrr_coldest_cluster_ir'
iasiname( 8)='avhrr_warmest_cluster_ir'
iasiname( 9)='avhrr_largest_cluster_ir'
iasiname(10)='avhrr_num_clusters'

rc = ODB_varindex(h, '@iasi', iasiname(1:iasilen), iasiidx(1:iasilen))

idx_iasi%l_provider_qc               = iasiidx( 1)
idx_iasi%l_avhrr_max_cluster         = iasiidx( 2)
idx_iasi%l_avhrr_mean_ir             = iasiidx( 3)
idx_iasi%l_avhrr_stddev_ir           = iasiidx( 4)
idx_iasi%l_avhrr_mean_vis            = iasiidx( 5)
idx_iasi%l_avhrr_stddev_vis          = iasiidx( 6)
idx_iasi%l_avhrr_coldest_cluster_ir  = iasiidx(7)
idx_iasi%l_avhrr_warmest_cluster_ir  = iasiidx(8)
idx_iasi%l_avhrr_largest_cluster_ir  = iasiidx(9)
idx_iasi%l_avhrr_num_clusters        = iasiidx(10)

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
satobname(12)='height_assignment_method'
satobname(13)='tracer_correlation_method'
satobname(14)='land_sea'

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
idx_satob%l_ham           = satobidx(12)
idx_satob%l_tcm           = satobidx(13)
idx_satob%l_ls            = satobidx(14)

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
reo3name(18)='snow_ice_indicator'
reo3name(19)='surface_type_indicator'
reo3name(20)='methane_correction'
reo3name(21)='surface_height'
reo3name(22)='retrsource'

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
idx_reo3%l_snow_ice_indicator     = reo3idx( 18)
idx_reo3%l_surface_type_indicator = reo3idx( 19)
idx_reo3%l_methane_correction     = reo3idx( 20)
idx_reo3%l_surface_height         = reo3idx( 21)
idx_reo3%l_retrsource             = reo3idx( 22)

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


!-- Get ODBtable components for smos

smosname=' '
smosname( 1)='snapshot_id'
smosname( 2)='grid_point_id'
smosname( 3)='electron_count'
smosname( 4)='sun_bt'
smosname( 5)='snapshot_acc'
smosname( 6)='rad_acc_pure'
smosname( 7)='rad_acc_cross'
smosname( 8)='footprint_axis_1'
smosname( 9)='footprint_axis_2'
smosname(10)='polarisation'
smosname(11)='water_fraction'
smosname(12)='incidence_angle'
smosname(13)='faradey_rot_angle'
smosname(14)='pixel_rot_angle'
smosname(15)='info'
smosname(16)='snapshot_quality'

rc = ODB_varindex(h, '@smos' , smosname(1:smoslen), smosidx(1:smoslen))

idx_smos%l_snapshot_id = smosidx( 1)
idx_smos%l_grid_point_id=smosidx( 2)
idx_smos%l_electron_count=smosidx( 3)
idx_smos%l_sun_bt=smosidx( 4)
idx_smos%l_snapshot_acc=smosidx( 5)
idx_smos%l_rad_acc_pure=smosidx( 6)
idx_smos%l_rad_acc_cross=smosidx( 7)
idx_smos%l_footprint_axis_1=smosidx( 8)
idx_smos%l_footprint_axis_2=smosidx( 9)
idx_smos%l_polarisation=smosidx( 10)
idx_smos%l_water_fraction=smosidx(11)
idx_smos%l_incidence_angle=smosidx(12)
idx_smos%l_faradey_rot_angle=smosidx(13)
idx_smos%l_pixel_rot_angle=smosidx(14)
idx_smos%l_info=smosidx(15)
idx_smos%l_snapshot_quality=smosidx(16)

IF (LHOOK) CALL DR_HOOK('GET_VARINDEX',1,ZHOOK_HANDLE)

end subroutine get_varindex
