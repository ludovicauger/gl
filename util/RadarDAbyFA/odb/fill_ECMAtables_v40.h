!!!!!!!
! DESC table
! all tables initialized to 0 
!!!!!

  subroutine fill_ecma_desc
  
  implicit none

! expver@desc  class@desc stream@desc type@desc
  ecma_desc(1,1)=odb_mdi
  ecma_desc(1,2)=odb_mdi
  ecma_desc(1,3)=odb_mdi
  ecma_desc(1,4)=odb_mdi

! andate@desc inidate@desc creadate@desc moddate@desc
  ecma_desc(1,5)=vdate
  ecma_desc(1,7)=vdate
  ecma_desc(1,9)=vdate
  ecma_desc(1,12)=vdate

! antime@desc initime@desc creatime@desc modtime@desc
  ecma_desc(1,6)=vtime
  ecma_desc(1,8)=vtime-13000_jprb
  ecma_desc(1,10)=vtime
  ecma_desc(1,13)=vtime

! creaby@desc modby@desc
  ecma_desc(1,11)=odb_mdi
  ecma_desc(1,14)=odb_mdi

! mxup_traj@desc
  ecma_desc(1,15)=0.0E+00

! numtsl@desc
  ecma_desc(1,16)=1.0E+00

! no Poolmasking ; will it work ?
! ecma_desc(1,17), ecma_desc(1,18)

! LINKOFFSET(timeslot_index)@desc
  ecma_desc(1,19)=0.0E+00

! LINKLEN(timeslot_index)@desc
  ecma_desc(1,20)=1.0E+00

! LINKOFFSET(fcdiagnostic)@desc, LINKLEN(fcdiagnostic)@desc
! ecma_desc(1,21), ecma_desc(1,22)

! latlon_rad@desc ( latitude,longitude in radians)
  ecma_desc(1,23)=0.0E+00

! enda_memeber@desc

  end subroutine fill_ecma_desc

!!!!!!!!!!!!!!!
! Table TSLTINDX
!!!!!!!!!!!!
!
  subroutine fill_ecma_tsltindx(obsinpool)

  implicit none

  integer, intent(in) :: obsinpool

! timeslot@timeslot_index
  ecma_tslotindx(1,1)=1.0E+00

! model_timestep@timeslot_index
  ecma_tslotindx(1,2)=odb_mdi
  
! enddate@timeslot_index
  ecma_tslotindx(1,3)=vdate

!  endtime@timeslot_index
  ecma_tslotindx(1,4)=vtime+13000.0_jprb

!  LINKOFFSET(index)@timeslot_index
  ecma_tslotindx(1,5)=0.0E+00

! LINKLEN(index)@timeslot_index
  ecma_tslotindx(1,6)=0.0E+00

  end subroutine fill_ecma_tsltindx

!!!!!!!!!!!!!!
! HDR table 
!!!!!!!!!!!!!!

  subroutine fill_ecma_header(obsno,seqn,jpt,offset,length)

  implicit none

  integer, intent(in) :: obsno,seqn,jpt,offset,length

!seqno@hdr, subseqno@hdr, bufrtype@hdr, subtype@hdr, subsetno@hdr

! groupid@hdr reportype@hdr
  ecma_hdr(obsno,6)=odb_mdi
  ecma_hdr(obsno,7)=odb_mdi

! obstype, codetype (13,2) for radar
  ecma_hdr(obsno,8)=13.0E+00
  ecma_hdr(obsno,9)=2.0E+00

! sensor@hdr,retrtype@hdr,instrument_type@hdr

! stalt(m)
  ecma_hdr(obsno,13)=xRADARobs(jpt,6)

! date
  ecma_hdr(obsno,14)=vdate
! time
  ecma_hdr(obsno,15)=vtime

! distribtype@hdr, distribid@hdr, gp_dist@hdr, gp_number@hdr, numlev@hdr
! numactiveb@hdr ( 0 at this stage! ) 
! sortbox@hdr

! sortbox@hdr
  ecma_hdr(obsno,23)=odb_mdi

! areatype@hdr, report_status@hdr, report_event1@hdr

! report_rdbflag@hdr (whatever it means)
  ecma_hdr(obsno,27)=136348168.0E+00

! report_blacklist@hdr, report_event2@hdr, thinningkey_1@hdr, thinningkey_2@hdr, thinningkey_3@hdr, 
! thinningtimekey@hdr, sitedep@hdr, source@hdr 

! lat@hdr
  ecma_hdr(obsno,36)=xRADARobs(jpt,2)
! lon@hdr
  ecma_hdr(obsno,37)=xRADARobs(jpt,3)

! trlat@hdr
  ecma_hdr(obsno,38)=-odb_mdi
! trlon@hdr
  ecma_hdr(obsno,39)=-odb_mdi

! links from header
! LINKOFFSET(modsurf)@hdr
!  ecma_hdr(obsno,40)=obsno-1

! LINKLEN(modsurf)@hdr
!  ecma_hdr(obsno,41)=1.0E+00

! statid@hdr REAL(8) string value
  ecma_hdr(obsno,42)=odb_mdi

! LINKOFFSET(conv)@hdr
  ecma_hdr(obsno,43)=0.0E+00
! LINKLEN(conv)@hdr
  ecma_hdr(obsno,44)=0.0E+00

! LINKOFFSET(sat)@hdr
  ecma_hdr(obsno,45)=obsno-1
! LINKLEN(sat)@hdr
  ecma_hdr(obsno,46)=1.0E+00

! LINKOFFSET(body)@hdr
  ecma_hdr(obsno,47)=offset
! LINKLEN(body)@hdr
  ecma_hdr(obsno,48)=length

! LINKOFFSET(errstat)@hdr
  ecma_hdr(obsno,49)=offset
! LINKLEN(errstat)@hdr
  ecma_hdr(obsno,50)=length

! mxup_traj@desc=0 next 6=0
! LINKOFFSET(update_1)@hdr, 
! LINKLEN(update_1)@hdr
! LINKOFFSET(update_2)@hdr
! LINKLEN(update_2)@hdr
! LINKOFFSET(update_3)@hdr
! LINKLEN(update_3)@hdr

! LINKOFFSET(auxiliary)@hdr, LINKLEN(auxiliary)@hdr,
! LINKOFFSET(ensemble)@hdr, LINKLEN(ensemble)@hdr
! LINKOFFSET(gbrad)@hdr, LINKLEN(gbrad)@hdr, 
! LINKOFFSET(raingg)@hdr, LINKLEN(raingg)@hdr
! LINKOFFSET(surfbody_feedback)@hdr, LINKLEN(surfbody_feedback)@hdr
! window_offset@hdr

  end subroutine fill_ecma_header

!!!!!!!!!!!!!!
! SAT table
!!!!!!!!!!!!!

  subroutine fill_ecma_sat(obsno,jpt,rdseq)

  implicit none

  integer, intent(in) :: obsno,jpt,rdseq

! satellite_identifier@sat
  ecma_sat(obsno,1)=xRADARobs(jpt,7)

! LINKOFFSET(radar_station)@sat INTEGER(4)
  ecma_sat(obsno,28)=rdseq
! LINKLEN(radar_station)@sat
  ecma_sat(obsno,29)=1.0E+00

! LINKOFFSET(radar)@sat INTEGER(4)
  ecma_sat(obsno,30)=obsno-1
! LINKLEN(radar)@sat
  ecma_sat(obsno,31)=1.0E+00

  end subroutine fill_ecma_sat

!!!!!!!!!!!!!!!!!
! RADAR STATION table
!!!!!!!!!!!!!!!!

  subroutine fill_ecma_radarstation

  implicit none

  integer :: jpt

  do jpt=1,nactiveradars

! ident@radar_station
  ecma_radarstation(jpt,1)=radstatable(jpt,1)
! type@radar_station
  ecma_radarstation(jpt,2)=odb_mdi
! lat@radar_station
  ecma_radarstation(jpt,3)=radstatable(jpt,2)
! lon@radar_station
  ecma_radarstation(jpt,4)=radstatable(jpt,3)
! stalt@radar_station
  ecma_radarstation(jpt,5)=radstatable(jpt,4)
! antenht@radar_station
  ecma_radarstation(jpt,6)=0.0E+00
! beamwidth@radar_station
  ecma_radarstation(jpt,7)=radstatable(jpt,5)
! frequency@radar_station
  ecma_radarstation(jpt,8)=5600000000.0E+00

  enddo

  end subroutine fill_ecma_radarstation

!!!!!!!!!!!!!!!
! RADAR table
!!!!!!!!!!!!!!!

  subroutine fill_ecma_radar(obsno,offset,length)

  implicit none

  integer, intent(in) :: obsno,offset,length

! LINKOFFSET(radar_body)@radar
  ecma_radar(obsno,33)=offset
! LINKLEN(radar_body)@radar
  ecma_radar(obsno,34)=length

  end subroutine fill_ecma_radar

!!!!!!!!!!!!!!!!!!
! BODY table
!!!!!!!!!!!!!!!!!!

  subroutine fill_ecma_body(datsq,jpt,jpt2)

  implicit none

  integer, intent(in) :: datsq,jpt,jpt2

! entryno@body
  ecma_body(datsq,1)=datsq
! obsvalue@body
  ecma_body(datsq,2)=xRADARdata(jpt,jpt2,2)
! varno@body
  ecma_body(datsq,3)=xRADARdata(jpt,jpt2,1)

  if ( xRADARdata(jpt,jpt2,1) == 192.0 .or. xRADARdata(jpt,jpt2,1) == 195.0 ) then
! vertco_type@body
  ecma_body(datsq,4)=2.0
! vertco_reference_1@body (Pa)
  ecma_body(datsq,5)=-odb_mdi
! vertco_reference_2@body (m a.m.s.l)
  ecma_body(datsq,6)=xRADARdata(jpt,jpt2,5)

  else if ( xRADARdata(jpt,jpt2,1) == 29.0 ) then
! strange as it may seem
  ecma_body(datsq,4)=1.0
  ecma_body(datsq,5)=xRADARdata(jpt,jpt2,5)
  ecma_body(datsq,6)=-odb_mdi

  else
  write(*,*) 'fillECMAtables: wrong varno ',xRADARdata(jpt,jpt2,1)
  call abort
  endif

! datum_anflag@body
! datum_status@body
! datum_event1@body
! datum_rdbflag@body
! datum_blacklist@body
! datum_event2@body
! varbc_ix@body
! biascorr@body
! biascorr_fg@body
! tbcorr@body
! wdeff_bcorr@body 

! an_depar@body
  ecma_body(datsq,18)=-odb_mdi

! fg_depart@body
  ecma_body(datsq,19)=-odb_mdi

! actual_depar@body REAL(8)

! qc_a@body, qc_l@body, qc_pge@body
! VarQC (not used)
  ecma_body(datsq,21)=-odb_mdi
  ecma_body(datsq,22)=-odb_mdi
  ecma_body(datsq,23)=-odb_mdi

! fc_sens_obs@body
! an_sens_obs@body
! jacobian_peak@body
! jacobian_peakl@body
! jacobian_hpeak@body
! jacobian_hpeakl@body

! mf_vertco_type@body
  ecma_body(datsq,30)=2.0E+00

! mf_log_p@body
! mf_stddev@body
! nlayer@body

  end subroutine fill_ecma_body

!!!!!!!!!!!!!!!
! RADAR BODY
!!!!!!!!!!!!!!! 

  subroutine fill_ecma_radarbody(datsq,jpt,jpt2)

  implicit none

  integer, intent(in) :: datsq,jpt,jpt2

! flgdyn@radar_body
  ecma_radarbody(datsq,1)=xRADARdata(jpt,jpt2,9)
! time@radar_body
  ecma_radarbody(datsq,2)=vtime
! distance@radar_body
  ecma_radarbody(datsq,3)=xRADARdata(jpt,jpt2,10)
! elevation@radar_body
  ecma_radarbody(datsq,4)=xRADARdata(jpt,jpt2,11)
! azimuth@radar_body
  ecma_radarbody(datsq,8)=xRADARdata(jpt,jpt2,12)

! press@radar_body, temp_1@radar_body, temp_2@radar_body

! q_1@radar_body
  ecma_radarbody(datsq,12)=xRADARdata(jpt,jpt2,13)
! q_2@radar_body
  ecma_radarbody(datsq,13)=xRADARdata(jpt,jpt2,14)
! q_1dv@radar_body
  ecma_radarbody(datsq,15)=xRADARdata(jpt,jpt2,15)

  end subroutine fill_ecma_radarbody 

!!!!!!!!!!!!!!
! ERRSTAT table
!!!!!!!!!!!!!

  subroutine fill_ecma_errstat(datsq,jpt,jpt2) 

  implicit none

  integer, intent(in) :: datsq,jpt,jpt2

! final_obs_error@errstat
  ecma_errstat(datsq,1)=xRADARdata(jpt,jpt2,7)

! obs_error@errstat
  ecma_errstat(datsq,2)=xRADARdata(jpt,jpt2,7)

! fg_error@errstat
  ecma_errstat(datsq,5)=-odb_mdi 

  end subroutine fill_ecma_errstat
