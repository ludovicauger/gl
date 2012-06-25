subroutine get_odb2bufr_varindex(h)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *get_odb2bufr_varindex*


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

!          2007-10-09 - K. Scipal - Introduced ASCAT soil moiosture & flags
!---------------------------------------------------------------------------

USE odb_module
USE odb2bufr_varindex_module
USE init_module

implicit none

INTEGER(KIND=JPIM), intent(in)  :: h
INTEGER(KIND=JPIM)              :: i
CHARACTER(LEN=4)                :: c_up_no
INTEGER(KIND=JPIM)              :: rc
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!   !-- Get ODBtable components indices for hdr

!-- Get ODBtable components indices for hdr

IF (LHOOK) CALL DR_HOOK('GET_ODB2BUFR_VARINDEX',0,ZHOOK_HANDLE)
hdrname=' '
hdrname( 1)='subtype@hdr'
hdrname( 2)='bufrtype@hdr'
hdrname( 3)='date@hdr'
hdrname( 4)='time@hdr'
hdrname( 5)='statid@hdr'
hdrname( 6)='rdbflag@hdr'
hdrname( 7)='lat@hdr'
hdrname( 8)='lon@hdr'
hdrname( 9)='numlev@hdr'
hdrname(10)='varno_presence@hdr'
hdrname(11)='linkoffset(bufr)@hdr'
hdrname(12)='linkoffset(body)@hdr'
hdrname(13)='seqno@hdr'
hdrname(14)='subsetno@hdr'
hdrname(15)='stalt@hdr'
hdrname(16)='anemoht@hdr'
hdrname(17)='linkoffset(errstat)@hdr'
hdrname(18)='event1@hdr'
hdrname(19)='blacklist@hdr'
hdrname(20)='status@hdr'
hdrname(21)='event2@hdr'
hdrname(22)='station_type@hdr'
hdrname(23)='sensor@hdr'
hdrname(24)='satinst@hdr'
hdrname(25)='satname_1@hdr'
hdrname(26)='satname_2@hdr'



rc = ODB_varindex(h, 'fb_gethdr',hdrname(1:hdrlen), hdridx(1:hdrlen))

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
i_event1        = hdridx(18)
i_blacklist     = hdridx(19)
i_status        = hdridx(20)
i_event2        = hdridx(21)
i_station_type  = hdridx(22)
i_sensor        = hdridx(23)
i_satinst       = hdridx(24)
i_satname_1     = hdridx(25)
i_satname_2     = hdridx(26)



!-- Get ODBtable components indices for body

bodyname=' '
bodyname( 1)='varno@body'
bodyname( 2)='vertco_type@body'
bodyname( 3)='rdbflag@body'
bodyname( 4)='anflag@body'
bodyname( 5)='status@body'
bodyname( 6)='event1@body'
bodyname( 7)='blacklist@body'
bodyname( 8)='entryno@body'
bodyname( 9)='press@body'
bodyname(10)='press_rl@body'
bodyname(11)='obsvalue@body'
bodyname(12)='aux_1@body'
bodyname(13)='event2@body'
bodyname(14)='ppcode@body'
bodyname(15)='level@body'
bodyname(16)='an_depar@body'
bodyname(17)='fg_depar@body'
bodyname(18)='fg_check_1@body'
bodyname(19)='fg_check_2@body'
bodyname(20)='biascorr@body'
bodyname(21)='nlayer@body'

rc = ODB_varindex(h, 'fb_getbody', bodyname(1:bodylen), bodyidx(1:bodylen))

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
errstatname( 1)='final_obs_error@errstat'
errstatname( 2)='obs_error@errstat'
errstatname( 3)='pers_error@errstat'
errstatname( 4)='repres_error@errstat'
errstatname( 5)='fg_error@errstat'

rc = ODB_varindex(h, 'fb_geterrstat', errstatname(1:errstatlen), errstatidx(1:errstatlen))

m_final_obs_error = errstatidx( 1)
m_obs_error       = errstatidx( 2)
m_pers_error      = errstatidx( 3)
m_repres_error    = errstatidx( 4)
m_fg_error        = errstatidx( 5)



!-- Get ODBtable components for update

 updatename=' '
 do i=1,number_of_updates
  c_up_no=' '
  write(c_up_no,'(i4)') i
  updatename(1,i)='initial@update_'//trim(adjustl(c_up_no))
  updatename(2,i)='hires@update_'//trim(adjustl(c_up_no))
  updatename(3,i)='lores@update_'//trim(adjustl(c_up_no))
  updatename(4,i)='final@update_'//trim(adjustl(c_up_no))
  rc = ODB_varindex(h, 'fb_getupdate_'//trim(adjustl(c_up_no)),updatename(1:updatelen,i),updateidx(1:updatelen,i))
  m_update(1,i)=updateidx(1,i)
  m_update(2,i)=updateidx(2,i)
  m_update(3,i)=updateidx(3,i)
  m_update(4,i)=updateidx(4,i)
 end do


!   satobname=' '
!   satobname( 1)='comp_method@satob'
!   satobname( 2)='instdata@satob'
!   satobname( 3)='dataproc@satob'
!   satobname( 4)='p_old@satob'
!   satobname( 5)='u_old@satob'
!   satobname( 6)='v_old@satob'

!   rc = ODB_varindex(h, 'fb_getsatob', satobname(1:satoblen), satobidx(1:satoblen))

!   m_comp_method= satobidx(1)
!   m_instdata   = satobidx(2)
!   m_dataproc   = satobidx(3)
!   m_p_old      = satobidx(4)
!   m_u_old      = satobidx(5)
!   m_v_old      = satobidx(6)


atovs_predname=' '
atovs_predname( 1)='predictor_1@atovs_pred'
atovs_predname( 2)='predictor_2@atovs_pred'
atovs_predname( 3)='predictor_3@atovs_pred'
atovs_predname( 4)='predictor_4@atovs_pred'
atovs_predname( 5)='predictor_5@atovs_pred'
atovs_predname( 6)='predictor_6@atovs_pred'
atovs_predname( 7)='predictor_7@atovs_pred'
atovs_predname( 8)='predictor_8@atovs_pred'
atovs_predname( 9)='predictor_9@atovs_pred'
atovs_predname(10)='predictor_10@atovs_pred'
atovs_predname(11)='predictor_11@atovs_pred'
atovs_predname(12)='predictor_12@atovs_pred'
atovs_predname(13)='predictor_13@atovs_pred'
atovs_predname(14)='predictor_14@atovs_pred'
atovs_predname(15)='predictor_15@atovs_pred'
atovs_predname(16)='predictor_16@atovs_pred'
atovs_predname(17)='skintemp@atovs_pred'

rc = ODB_varindex(h, 'fb_getatovs_pred', atovs_predname(1:atovs_predlen), atovs_predidx(1:atovs_predlen))

i_predictor_1=atovs_predidx( 1)
i_predictor_2=atovs_predidx( 2)
i_predictor_3=atovs_predidx( 3)
i_predictor_4=atovs_predidx( 4)
i_predictor_5=atovs_predidx( 5)
i_predictor_6=atovs_predidx( 6)
i_predictor_7=atovs_predidx( 7)
i_predictor_8=atovs_predidx( 8)
i_predictor_9=atovs_predidx( 9)
i_predictor_10=atovs_predidx(10)
i_predictor_11=atovs_predidx(11)
i_predictor_12=atovs_predidx(12)
i_predictor_13=atovs_predidx(13)
i_predictor_14=atovs_predidx(14)
i_predictor_15=atovs_predidx(15)
i_predictor_16=atovs_predidx(16)
i_skintemp     =atovs_predidx(17)

!-- Get ODBtable components for scatt

scattname=' '
scattname( 1)='cellno@scatt'
scattname( 2)='nretr_amb@scatt'
scattname( 3)='prodflag@scatt'
scattname( 4)='wvc_qf@scatt'

rc = ODB_varindex(h, 'fb_getscatt', scattname(1:scattlen), scattidx(1:scattlen))

l_cellno    = scattidx( 1)
l_nretr_amb = scattidx( 2)
l_prodflag  = scattidx( 3)
l_wvc_qf    = scattidx( 4)

!-- Get ODBtable components for scatt_body

scatt_bodyname=' '
scatt_bodyname( 1)='azimuth@scatt_body'
scatt_bodyname( 2)='incidence@scatt_body'
scatt_bodyname( 3)='kp@scatt_body'
scatt_bodyname( 4)='invresid@scatt_body'
scatt_bodyname( 5)='dirskill@scatt_body'
scatt_bodyname( 6)='mpc@scatt_body'
scatt_bodyname( 7)='kp_qf@scatt_body'
scatt_bodyname( 8)='sigma0_qf@scatt_body'
scatt_bodyname( 9)='sigma0_sm@scatt_body'
scatt_bodyname(10)='soilmoist_sd@scatt_body'
scatt_bodyname(11)='soilmoist_cf@scatt_body'
scatt_bodyname(12)='soilmoist_pf@scatt_body'
scatt_bodyname(13)='land_fraction@scatt_body'
scatt_bodyname(14)='wetland_fraction@scatt_body'
scatt_bodyname(15)='topo_complex@scatt_body'


rc = ODB_varindex(h, 'fb_getscatt_body', scatt_bodyname(1:scatt_bodylen), scatt_bodyidx(1:scatt_bodylen))

m_azimuth    = scatt_bodyidx( 1)
m_incidence  = scatt_bodyidx( 2)
m_kp         = scatt_bodyidx( 3)
m_invresid   = scatt_bodyidx( 4)
m_dirskill   = scatt_bodyidx( 5)
m_mpc        = scatt_bodyidx( 6)
m_kp_qf      = scatt_bodyidx( 7)
m_sigma0_qf  = scatt_bodyidx( 8)
m_sigma0_sm  = scatt_bodyidx( 9)
m_soilmoist_sd=scatt_bodyidx(10)
m_soilmoist_cf=scatt_bodyidx(11)
m_soilmoist_pf=scatt_bodyidx(12)
m_land_fraction=scatt_bodyidx(13)
m_wetland_fraction=scatt_bodyidx(14)
m_topo_complex=scatt_bodyidx(15)

IF (LHOOK) CALL DR_HOOK('GET_ODB2BUFR_VARINDEX',1,ZHOOK_HANDLE)



end subroutine get_odb2bufr_varindex
