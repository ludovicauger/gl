subroutine get_varindex(handle, h)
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
!     2010-10-28  J. Munoz      Naming consistency for smos table
!     2011-11-22  C. Lupu       More Met-9 ASR entries
!     2012-04-13  M. Rennie     Remove Aeolus
!---------------------------------------------------------------------------

use b2o_internal
USE varindex_module

implicit none

type(b2o_handle_t), intent(inout) :: handle
INTEGER(KIND=JPIM), intent(in)  :: h

INTEGER(KIND=JPIM)              :: i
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
hdrname(10)='linkoffset(sat)'
hdrname(11)='linkoffset(body)'
hdrname(12)='linkoffset(conv)'
hdrname(13)='linkoffset(errstat)'
hdrname(14)='seqno'
hdrname(15)='subsetno'
hdrname(16)='retrtype'
hdrname(17)='source'
hdrname(18)='distribtype'
hdrname(19)='groupid'
hdrname(20)='reportype'
hdrname(21)='obstype'
hdrname(22)='codetype'
hdrname(23)='sensor'
hdrname(24)='stalt'
hdrname(25)='instrument_type'
hdrname(26)='report_event1'

call b2o_varindex(handle, h, '@hdr',hdrname(1:hdrlen), hdridx(1:hdrlen))

i_subtype       = hdridx(1)
i_bufrtype      = hdridx(2)
i_date          = hdridx(3)
i_time          = hdridx(4)
i_statid        = hdridx(5)
i_rdbflag       = hdridx(6)
i_lat           = hdridx(7)
i_lon           = hdridx(8)
i_numlev        = hdridx(9)
i_sat           = hdridx(10)
i_body          = hdridx(11)
i_conv          = hdridx(12)
i_errstat       = hdridx(13)
i_seqno         = hdridx(14)
i_subsetno      = hdridx(15)
i_retrtype      = hdridx(16)
i_source        = hdridx(17)
i_distribtype   = hdridx(18)
i_groupid       = hdridx(19)
i_reportype     = hdridx(20)
i_obstype       = hdridx(21)
i_codetype      = hdridx(22)
i_sensor        = hdridx(23)
i_stalt         = hdridx(24)
i_instrument_type = hdridx(25)
i_report_event1 = hdridx(26)

!-- Get ODBtable components indices for body

bodyname=' '
bodyname( 1)='varno'
bodyname( 2)='vertco_type'
bodyname( 3)='datum_rdbflag'
bodyname( 4)='entryno'
bodyname( 5)='vertco_reference_1'
bodyname( 6)='vertco_reference_2'
bodyname( 7)='obsvalue'
bodyname( 8)='nlayer'
bodyname( 9)='biascorr'
bodyname(10)='tbcorr'
bodyname(11)='wdeff_bcorr'
bodyname(12)='an_depar'
bodyname(13)='fg_depar'

call b2o_varindex(handle, h, '@body', bodyname(1:bodylen), bodyidx(1:bodylen))

j_varno           =bodyidx( 1)
j_vertco_type     =bodyidx( 2)
j_rdbflag         =bodyidx( 3)
j_entryno         =bodyidx( 4)
j_press           =bodyidx( 5)
j_press_rl        =bodyidx( 6)
j_obsvalue        =bodyidx( 7)
j_nlayer          =bodyidx( 8)
j_biascorr        =bodyidx( 9)
j_tbcorr          =bodyidx(10)
j_wdeff_bcorr     =bodyidx(11)
j_an_depar        =bodyidx(12)
j_fg_depar        =bodyidx(13)

!-- Get ODBtable components for errstat

errstatname=' '
errstatname( 1)='final_obs_error'
errstatname( 2)='obs_error'
errstatname( 3)='repres_error'
errstatname( 4)='pers_error'
errstatname( 5)='fg_error'
errstatname( 6)='obs_ak_error'

call b2o_varindex(handle, h, '@errstat', errstatname(1:errstatlen), errstatidx(1:errstatlen))

m_final_obs_error = errstatidx( 1)
m_obs_error       = errstatidx( 2)
m_repres_error    = errstatidx( 3)
m_pers_error      = errstatidx( 4)
m_fg_error        = errstatidx( 5)
m_obs_ak_error    = errstatidx( 6)


!-- Get ODBtable components indices for sat

satname=' '
satname(1)='satellite_identifier'
satname(2)='linkoffset(resat)'
satname(3)='linkoffset(satob)'
satname(4)='linkoffset(scatt)'
satname(5)='linkoffset(ssmi)'
satname(6)='linkoffset(smos)'
satname(7)='linkoffset(radiance)'
satname(8)='linkoffset(gnssro)'
satname(9)='gen_centre'
satname(10)='gen_subcentre'
satname(11)='datastream'
satname(12)='solar_zenith'
satname(13)='solar_azimuth'
satname(14)='zenith'
satname(15)='azimuth'
satname(16)='satellite_instrument'


call b2o_varindex(handle, h, '@sat', satname(1:satlen), satidx(1:satlen))

k_satid         = satidx(1)
k_resat          = satidx(2)
k_satob         = satidx(3)
k_scatt         = satidx(4)
k_ssmi          = satidx(5)
k_smos          = satidx(6)
k_rad           = satidx(7)
k_gnssro        = satidx(8)
k_gen_centre    = satidx(9)
k_gen_subcentre = satidx(10)
k_datastream    = satidx(11)
k_solar_zenith  = satidx(12)
k_solar_azimuth = satidx(13)
k_zenith        = satidx(14)
k_azimuth       = satidx(15)
k_satinst       = satidx(16)


!-- Get ODBtable components for conv

convname=' '
convname( 1)='flight_phase'
convname( 2)='anemoht'
convname( 3)='station_type'
convname( 4)='sonde_type'
convname( 5)='baroht'
convname( 6)='flight_dp_o_dt'
convname( 7)='linkoffset(conv_body)'

call b2o_varindex(handle, h, '@conv', convname(1:convlen), convidx(1:convlen))

idx_conv%n_flight_phase           = convidx( 1)
idx_conv%n_anemoht                = convidx( 2)
idx_conv%n_station_type           = convidx( 3)
idx_conv%n_sonde_type             = convidx( 4)
idx_conv%n_baroht                 = convidx( 5)
idx_conv%n_flight_dp_o_dt         = convidx( 6)
idx_conv%n_conv_body              = convidx( 7)

!-- Get ODBtable components for conv_body

conv_bodyname=' '
conv_bodyname( 1)='ppcode'
conv_bodyname( 2)='level'
conv_bodyname( 3)='datum_qcflag'

call b2o_varindex(handle, h, '@conv_body', conv_bodyname(1:conv_bodylen), conv_bodyidx(1:conv_bodylen))

idx_conv_body%n_ppcode                  = conv_bodyidx( 1)
idx_conv_body%n_level                   = conv_bodyidx( 2)
idx_conv_body%n_datum_qcflag            = conv_bodyidx( 3)

!-- Get ODBtable components for radiance

radname=' '
radname( 1)='orbit'
radname( 2)='scanline'
radname( 3)='scanpos'
radname( 4)='typesurf'
radname( 5)='cldcover'
radname( 6)='corr_version'
radname( 7)='linkoffset(radiance_body)'
radname( 8)='linkoffset(collocated_imager_information)'
radname( 9)='asr_pclear'
radname(10)='asr_pcloudy'
radname(11)='asr_pcloudy_low'
radname(12)='asr_pcloudy_middle'
radname(13)='asr_pcloudy_high'

call b2o_varindex(handle, h, '@radiance', radname(1:radlen), radidx(1:radlen))

idx_rad%r_orbit                        = radidx( 1)
idx_rad%r_scanline                     = radidx( 2)
idx_rad%r_scanpos                      = radidx( 3)
idx_rad%r_typesurf                     = radidx( 4)
idx_rad%r_cldcover                     = radidx( 5)
idx_rad%r_corr_version                 = radidx( 6)
idx_rad%r_rad_body                     = radidx( 7)
idx_rad%r_collocated_imager_info       = radidx( 8)
idx_rad%r_asr_pclear                   = radidx( 9)
idx_rad%r_asr_pcloudy                  = radidx(10)
idx_rad%r_asr_pcloudy_low              = radidx(11)
idx_rad%r_asr_pcloudy_middle           = radidx(12)
idx_rad%r_asr_pcloudy_high             = radidx(13)

!-- Get ODBtable components for radiance_body
radbodyname=' '
radbodyname(1)='csr_pclear'
radbodyname(2)='cold_nedt'
radbodyname(3)='warm_nedt'
radbodyname(4)='channel_qc'
call b2o_varindex(handle, h, '@radiance_body', radbodyname(1:radbodylen), radbodyidx(1:radbodylen))

idx_radbody%r_csr_pclear =radbodyidx(1)
idx_radbody%r_cold_nedt  =radbodyidx(2)
idx_radbody%r_warm_nedt  =radbodyidx(3)
idx_radbody%r_channel_qc =radbodyidx(4)

!   Get ODBtable component indices for collocated imager information

collocated_imager_infoname=' '
collocated_imager_infoname( 1)='provider_qc'
collocated_imager_infoname( 2)='avhrr_max_cluster'
collocated_imager_infoname( 3)='avhrr_mean_ir'
collocated_imager_infoname( 4)='avhrr_stddev_ir'
collocated_imager_infoname( 5)='avhrr_mean_vis'
collocated_imager_infoname( 6)='avhrr_stddev_vis'
collocated_imager_infoname( 7)='avhrr_coldest_cluster_ir'
collocated_imager_infoname( 8)='avhrr_warmest_cluster_ir'
collocated_imager_infoname( 9)='avhrr_largest_cluster_ir'
collocated_imager_infoname(10)='avhrr_num_clusters'
collocated_imager_infoname(11)='avhrr_stddev_ir2'
collocated_imager_infoname(12)='avhrr_frac_cl1'
collocated_imager_infoname(13)='avhrr_frac_cl2'
collocated_imager_infoname(14)='avhrr_frac_cl3'
collocated_imager_infoname(15)='avhrr_frac_cl4'
collocated_imager_infoname(16)='avhrr_frac_cl5'
collocated_imager_infoname(17)='avhrr_frac_cl6'
collocated_imager_infoname(18)='avhrr_frac_cl7'
collocated_imager_infoname(19)='avhrr_m_ir1_cl1'
collocated_imager_infoname(20)='avhrr_m_ir1_cl2'
collocated_imager_infoname(21)='avhrr_m_ir1_cl3'
collocated_imager_infoname(22)='avhrr_m_ir1_cl4'
collocated_imager_infoname(23)='avhrr_m_ir1_cl5'
collocated_imager_infoname(24)='avhrr_m_ir1_cl6'
collocated_imager_infoname(25)='avhrr_m_ir1_cl7'
collocated_imager_infoname(26)='avhrr_m_ir2_cl1'
collocated_imager_infoname(27)='avhrr_m_ir2_cl2'
collocated_imager_infoname(28)='avhrr_m_ir2_cl3'
collocated_imager_infoname(29)='avhrr_m_ir2_cl4'
collocated_imager_infoname(30)='avhrr_m_ir2_cl5'
collocated_imager_infoname(31)='avhrr_m_ir2_cl6'
collocated_imager_infoname(32)='avhrr_m_ir2_cl7'
collocated_imager_infoname(33)='avhrr_fg_ir1'
collocated_imager_infoname(34)='avhrr_fg_ir2'
collocated_imager_infoname(35)='avhrr_cloud_flag'

call b2o_varindex(handle, h, '@collocated_imager_information', collocated_imager_infoname(1:collocated_imager_info_len), &
                      collocated_imager_infoidx(1:collocated_imager_info_len))

idx_collocated_imager_info%l_provider_qc               = collocated_imager_infoidx( 1)
idx_collocated_imager_info%l_avhrr_max_cluster         = collocated_imager_infoidx( 2)
idx_collocated_imager_info%l_avhrr_mean_ir             = collocated_imager_infoidx( 3)
idx_collocated_imager_info%l_avhrr_stddev_ir           = collocated_imager_infoidx( 4)
idx_collocated_imager_info%l_avhrr_mean_vis            = collocated_imager_infoidx( 5)
idx_collocated_imager_info%l_avhrr_stddev_vis          = collocated_imager_infoidx( 6)
idx_collocated_imager_info%l_avhrr_coldest_cluster_ir  = collocated_imager_infoidx(7)
idx_collocated_imager_info%l_avhrr_warmest_cluster_ir  = collocated_imager_infoidx(8)
idx_collocated_imager_info%l_avhrr_largest_cluster_ir  = collocated_imager_infoidx(9)
idx_collocated_imager_info%l_avhrr_num_clusters        = collocated_imager_infoidx(10)
idx_collocated_imager_info%l_avhrr_stddev_ir2          = collocated_imager_infoidx(11)
idx_collocated_imager_info%l_avhrr_frac_cl1            = collocated_imager_infoidx(12)
idx_collocated_imager_info%l_avhrr_frac_cl2            = collocated_imager_infoidx(13)
idx_collocated_imager_info%l_avhrr_frac_cl3            = collocated_imager_infoidx(14)
idx_collocated_imager_info%l_avhrr_frac_cl4            = collocated_imager_infoidx(15)
idx_collocated_imager_info%l_avhrr_frac_cl5            = collocated_imager_infoidx(16)
idx_collocated_imager_info%l_avhrr_frac_cl6            = collocated_imager_infoidx(17)
idx_collocated_imager_info%l_avhrr_frac_cl7            = collocated_imager_infoidx(18)
idx_collocated_imager_info%l_avhrr_m_ir1_cl1           = collocated_imager_infoidx(19)
idx_collocated_imager_info%l_avhrr_m_ir1_cl2           = collocated_imager_infoidx(20)
idx_collocated_imager_info%l_avhrr_m_ir1_cl3           = collocated_imager_infoidx(21)
idx_collocated_imager_info%l_avhrr_m_ir1_cl4           = collocated_imager_infoidx(22)
idx_collocated_imager_info%l_avhrr_m_ir1_cl5           = collocated_imager_infoidx(23)
idx_collocated_imager_info%l_avhrr_m_ir1_cl6           = collocated_imager_infoidx(24)
idx_collocated_imager_info%l_avhrr_m_ir1_cl7           = collocated_imager_infoidx(25)
idx_collocated_imager_info%l_avhrr_m_ir2_cl1           = collocated_imager_infoidx(26)
idx_collocated_imager_info%l_avhrr_m_ir2_cl2           = collocated_imager_infoidx(27)
idx_collocated_imager_info%l_avhrr_m_ir2_cl3           = collocated_imager_infoidx(28)
idx_collocated_imager_info%l_avhrr_m_ir2_cl4           = collocated_imager_infoidx(29)
idx_collocated_imager_info%l_avhrr_m_ir2_cl5           = collocated_imager_infoidx(30)
idx_collocated_imager_info%l_avhrr_m_ir2_cl6           = collocated_imager_infoidx(31)
idx_collocated_imager_info%l_avhrr_m_ir2_cl7           = collocated_imager_infoidx(32)
idx_collocated_imager_info%l_avhrr_fg_ir1              = collocated_imager_infoidx(33)
idx_collocated_imager_info%l_avhrr_fg_ir2              = collocated_imager_infoidx(34)
idx_collocated_imager_info%l_avhrr_cloud_flag          = collocated_imager_infoidx(35)

!   Get ODBtable component indices for satob

satobname=' '
satobname(1)='comp_method'
satobname(2)='instdata'
satobname(3)='dataproc'
satobname(4)='qi_fc'
satobname(5)='rff'
satobname(6)='qi_nofc'
satobname(7)='segment_size_x'
satobname(8)='segment_size_y'
satobname(9)='tb'
satobname(10)='chan_freq'
satobname(11)='height_assignment_method'
satobname(12)='tracer_correlation_method'
satobname(13)='land_sea'
satobname(14)='ee'

call b2o_varindex(handle, h, '@satob', satobname(1:satoblen), satobidx(1:satoblen))

idx_satob%l_comp_method   = satobidx(1)
idx_satob%l_instdata      = satobidx(2)
idx_satob%l_dataproc      = satobidx(3)
idx_satob%l_qi_fc         = satobidx(4)
idx_satob%l_rff           = satobidx(5)
idx_satob%l_qi_nofc       = satobidx(6)
idx_satob%l_segment_size_x = satobidx(7)
idx_satob%l_segment_size_y = satobidx(8)
idx_satob%l_tb            = satobidx(9)
idx_satob%l_chan_freq     = satobidx(10)
idx_satob%l_ham           = satobidx(11)
idx_satob%l_tcm           = satobidx(12)
idx_satob%l_ls            = satobidx(13)
idx_satob%l_ee            = satobidx(14)

!-- Get ODBtable components for scatt

scattname=' '
scattname( 1)='cellno'
scattname( 2)='nretr_amb'
scattname( 3)='prodflag'
scattname( 4)='linkoffset(scatt_body)'
scattname( 5)='wvc_qf'

call b2o_varindex(handle, h, '@scatt', scattname(1:scattlen), scattidx(1:scattlen))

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
scatt_bodyname( 5)='mpc'
scatt_bodyname( 6)='kp_qf'
scatt_bodyname( 7)='sigma0_qf'
scatt_bodyname( 8)='sigma0_sm'
scatt_bodyname( 9)='soilmoist_sd'
scatt_bodyname(10)='soilmoist_cf'
scatt_bodyname(11)='soilmoist_pf'
scatt_bodyname(12)='land_fraction'
scatt_bodyname(13)='wetland_fraction'
scatt_bodyname(14)='topo_complex'

call b2o_varindex(handle, h, '@scatt_body', scatt_bodyname(1:scatt_bodylen), scatt_bodyidx(1:scatt_bodylen))

idx_scatt_body%m_azimuth    = scatt_bodyidx( 1)
idx_scatt_body%m_incidence  = scatt_bodyidx( 2)
idx_scatt_body%m_kp         = scatt_bodyidx( 3)
idx_scatt_body%m_invresid   = scatt_bodyidx( 4)
idx_scatt_body%m_mpc        = scatt_bodyidx( 5)
idx_scatt_body%m_kp_qf      = scatt_bodyidx( 6)
idx_scatt_body%m_sigma0_qf  = scatt_bodyidx( 7)
idx_scatt_body%m_sigma0_sm  = scatt_bodyidx( 8)
idx_scatt_body%m_soilmoist_sd=scatt_bodyidx( 9)
idx_scatt_body%m_soilmoist_cf=scatt_bodyidx(10)
idx_scatt_body%m_soilmoist_pf=scatt_bodyidx(11)
idx_scatt_body%m_land_fraction=scatt_bodyidx(12)
idx_scatt_body%m_wetland_fraction=scatt_bodyidx(13)
idx_scatt_body%m_topo_complex=scatt_bodyidx(14)

!-- Get ODBtable components for resat

resatname=' '
resatname( 1)='instrument_type'
resatname( 2)='product_type'
resatname( 3)='lat_fovcorner_1'
resatname( 4)='lat_fovcorner_2'
resatname( 5)='lat_fovcorner_3'
resatname( 6)='lat_fovcorner_4'
resatname( 7)='lon_fovcorner_1'
resatname( 8)='lon_fovcorner_2'
resatname( 9)='lon_fovcorner_3'
resatname(10)='lon_fovcorner_4'
resatname(11)='solar_elevation'
resatname(12)='scanpos'
resatname(13)='cloud_cover'
resatname(14)='cloud_top_press'
resatname(15)='quality_retrieval'
resatname(16)='number_layers'
resatname(17)='linkoffset(resat_averaging_kernel)'
resatname(18)='snow_ice_indicator'
resatname(19)='surface_type_indicator'
resatname(20)='methane_correction'
resatname(21)='surface_height'
resatname(22)='retrsource'

call b2o_varindex(handle, h, '@resat', resatname(1:resatlen), resatidx(1:resatlen))

idx_resat%l_instrument_type        = resatidx( 1)
idx_resat%l_product_type           = resatidx( 2)
idx_resat%l_lat_fovcorner_1        = resatidx( 3)
idx_resat%l_lat_fovcorner_2        = resatidx( 4)
idx_resat%l_lat_fovcorner_3        = resatidx( 5)
idx_resat%l_lat_fovcorner_4        = resatidx( 6)
idx_resat%l_lon_fovcorner_1        = resatidx( 7)
idx_resat%l_lon_fovcorner_2        = resatidx( 8)
idx_resat%l_lon_fovcorner_3        = resatidx( 9)
idx_resat%l_lon_fovcorner_4        = resatidx( 10)
idx_resat%l_solar_elevation        = resatidx( 11)
idx_resat%l_fov                    = resatidx( 12)
idx_resat%l_cloud_cover            = resatidx( 13)
idx_resat%l_cloud_top_press        = resatidx( 14)
idx_resat%l_quality_retrieval      = resatidx( 15)
idx_resat%l_number_layers          = resatidx( 16)
idx_resat%l_resat_ak               = resatidx( 17)
idx_resat%l_snow_ice_indicator     = resatidx( 18)
idx_resat%l_surface_type_indicator = resatidx( 19)
idx_resat%l_methane_correction     = resatidx( 20)
idx_resat%l_surface_height         = resatidx( 21)
idx_resat%l_retrsource             = resatidx( 22)

!-- Get ODBtable components for resat_ak

resat_akname=' '
resat_akname( 1)='nak'
do i = 1, resat_max_nak
   c_up_no=' '
   write(c_up_no,'(i4)') i
   resat_akname(i+1)='wak_'//trim(adjustl(c_up_no))
   resat_akname(i+1+resat_max_nak)='pak_'//trim(adjustl(c_up_no))
   resat_akname(i+1+2*resat_max_nak)='apak_'//trim(adjustl(c_up_no))
end do
call b2o_varindex(handle, h, '@resat_averaging_kernel', resat_akname(1:resat_aklen), resat_akidx(1:resat_aklen))
idx_resat_ak%m_nak    = resat_akidx( 1)
do i = 1, resat_max_nak
   idx_resat_ak%m_wak(i) = resat_akidx(i+1)
   idx_resat_ak%m_pak(i) = resat_akidx(i+1+resat_max_nak)
   idx_resat_ak%m_apak(i) = resat_akidx(i+1+2*resat_max_nak)
end do


!-- Get ODBtable components for gnssro

gnssro_name=' '
gnssro_name(1)='radcurv'
gnssro_name(2)='undulation'

call b2o_varindex(handle, h, '@gnssro' , gnssro_name(1:gnssro_len), gnssro_idx(1:gnssro_len))

idx_gnssro%g_radcurv = gnssro_idx( 1)
idx_gnssro%g_undulation=gnssro_idx( 2)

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

call b2o_varindex(handle, h, '@smos' , smosname(1:smoslen), smosidx(1:smoslen))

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
