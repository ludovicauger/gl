! xRADARobs
!
!  1 = orography@modsurf REAL(8) pk9real (m)
!  2 = lat@hdr REAL(8) pk9real ( obs location radians )
!  3 = lon@hdr REAL(8) pk9real ( obs location radians )
!  4 = trlat@hdr REAL(8) pk9real ( obs location gp coordinates )
!  5 = trlon@hdr REAL(8) pk9real ( obs location gp coordinates )
!  6 = stalt@hdr/stalt@radar_station REAL(8) pk9real (meters)
!  7 = satellite_identifier@sat INTEGER(4) pk1int (wmoid)
!  8 = lat@radar_station REAL(8) pk9real (radar location degrees)
!  9 = lon@radar_station REAL(8) pk9real (radar location degrees)
! 10 = beamwidth@radar_station REAL(8) pk9real (degrees)
!
! xRADARdata
!
!  1 = varno@body INTEGER(4) pk1int
!  2 = obsvalue@body REAL(8) pk9real
!  3 = vertco_type@body INTEGER(4) pk1int
!  4 = vertco_reference_1@body REAL(8) pk9real
!  5 = vertco_reference_2@body REAL(8) pk9real
!  6 = fg_depar@body REAL(8) pk9real
!  7 = obs_error@errstat REAL(8) pk9real
!  8 = fg_error@errstat REAL(8) pk9real
!  9 = flgdyn@radar_body INTEGER(4) pk1int
! 10 = distance@radar_body REAL(8) pk9real
! 11 = elevation@radar_body REAL(8) pk9real
! 12 = azimuth@radar_body REAL(8) pk9real
! 13 = q_1@radar_body REAL(8) pk9real ; pseudo rh
! 14 = q_2@radar_body REAL(8) pk9real ; pseudorh - fg
! 15 = q_1dv@radar_body ; pseudo Z
!
! xAMDRobs
!
!  1 = lat@hdr REAL(8) pk9real (radians)
!  2 = lon@hdr REAL(8) pk9real
!  3 = trlat@hdr REAL(8) pk9real
!  4 = trlon@hdr REAL(8) pk9real
!  5 = orography@modsurf
!  6 = lsm@modsurf
!  7 = stalt@hdr REAL(8) pk9real

! xAMDRdata
!
!  1 = varno@body INTEGER(4) pk1int
!  2 = obsvalue@body REAL(8) pk9real
!  3 = vertco_reference_1@body REAL(8) pk9real (p Pa)
!  4 = vertco_reference_2@body REAL(8) pk9real ( h m)
!  5 = fg_depar@body REAL(8) pk9real
!  6 = obs_error@errstat REAL(8) pk9real
!  7 = fg_error@errstat REAL(8) pk9real
!
!!!!!!!
! DESC table
!!!!!

  subroutine fill_ccma_desc
  
  implicit none

! expver@desc  class@desc stream@desc type@desc
  ccma_desc(1,1)=odb_mdi
  ccma_desc(1,2)=odb_mdi
  ccma_desc(1,3)=odb_mdi
  ccma_desc(1,4)=odb_mdi

! andate@desc inidate@desc creadate@desc moddate@desc
  ccma_desc(1,5)=vdate
  ccma_desc(1,7)=vdate
  ccma_desc(1,9)=vdate
  ccma_desc(1,12)=vdate

! antime@desc initime@desc creatime@desc modtime@desc
  ccma_desc(1,6)=vtime
  ccma_desc(1,8)=vtime
  ccma_desc(1,10)=vtime
  ccma_desc(1,13)=vtime

! creaby@desc modby@desc
  ccma_desc(1,11)=odb_mdi
  ccma_desc(1,14)=odb_mdi

! mxup_traj@desc
  ccma_desc(1,15)=3.0E+00

! numtsl@desc
  ccma_desc(1,16)=1.0E+00

! no Poolmasking ; will it work ?
!  ccma_desc(1,17)=0.0E+00
!  ccma_desc(1,18)=1.0E+00

! LINKOFFSET(timeslot_index)@desc
  ccma_desc(1,19)=0.0E+00

! LINKLEN(timeslot_index)@desc
  ccma_desc(1,20)=1.0E+00

! LINKOFFSET(fcdiagnostic)@desc, LINKLEN(fcdiagnostic)@desc
!  ccma_desc(1,21)=0.0E+00
!  ccma_desc(1,22)=1.0E+00

! latlon_rad@desc ( latitude,longitude in radians)
  ccma_desc(1,23)=1.0E+00

! enda_memeber@desc
  
  end subroutine fill_ccma_desc

!!!!!!!!!!!!!!!
! Table TSLTINDX
!!!!!!!!!!!!
!
  subroutine fill_ccma_tsltindx(obsinpool)

  implicit none

  integer, intent(in) :: obsinpool

! timeslot@timeslot_index
  ccma_tslotindx(1,1)=1.0E+00

! model_timestep@timeslot_index
  ccma_tslotindx(1,2)=odb_mdi

! enddate@timeslot_index
  ccma_tslotindx(1,3)=vdate

!  endtime@timeslot_index
  ccma_tslotindx(1,4)=vtime+000059.0_jprb

!  LINKOFFSET(index)@timeslot_index
  ccma_tslotindx(1,5)=0.0E+00

! LINKLEN(index)@timeslot_index
  ccma_tslotindx(1,6)=obsinpool

  end subroutine fill_ccma_tsltindx

!!!!!!!!!!!!!!!!!!
! INDX table
!!!!!!!!!!!!!!!!!

  subroutine fill_ccma_index(pooln,obsno)

  implicit none

  integer, intent(in) :: pooln,obsno

! target@index
  ccma_indx(obsno,1)=pooln

! procid@index
  ccma_indx(obsno,2)=odb_mdi

! timeslot@index
  ccma_indx(obsno,3)=1.0E+00

! kset@index , abnob@index, mapomm@index, maptovscv@index ??
  ccma_indx(obsno,4)=odb_mdi
  ccma_indx(obsno,5)=odb_mdi
  ccma_indx(obsno,6)=odb_mdi
  ccma_indx(obsno,7)=odb_mdi

! LINKOFFSET(hdr)@index
  ccma_indx(obsno,8)=obsno-1

! LINKLEN(hdr)@index (one entry per link)
  ccma_indx(obsno,9)=1.0E+00

  end subroutine fill_ccma_index

!!!!!!!!!!!!!!
! HDR table 
!!!!!!!!!!!!!!

  subroutine fill_ccma_header(obsno,obsoffset,seqn,jpt,offset,length,obstype)

  implicit none

  integer, intent(in) :: obsno,obsoffset,seqn,jpt,offset,length,obstype

  select case (obstype)

  case (1)

! seqno@hdr
  ccma_hdr(obsno,1)=seqn
! groupid@hdr reportype@hdr
  ccma_hdr(obsno,6)=-odb_mdi
  ccma_hdr(obsno,7)=-odb_mdi
! obstype, codetype (13,2) for radar
  ccma_hdr(obsno,8)=13.0E+00
  ccma_hdr(obsno,9)=2.0E+00
! stalt(m)
  ccma_hdr(obsno,13)=xRADARobs(jpt,6)
! date
  ccma_hdr(obsno,14)=vdate
! time
  ccma_hdr(obsno,15)=vtime
! numactiveb@hdr
  ccma_hdr(obsno,21)=length
! sortbox@hdr
  ccma_hdr(obsno,23)=odb_mdi
! areatype@hdr
  ccma_hdr(obsno,24)=1.0E+00

! report_status@hdr
  ccma_hdr(obsno,25)=1.0E+00

! report_rdbflag@hdr
  ccma_hdr(obsno,27)=136348168.0E+00
! lat@hdr
  ccma_hdr(obsno,36)=xRADARobs(jpt,2)
! lon@hdr
  ccma_hdr(obsno,37)=xRADARobs(jpt,3)
! trlat@hdr
  ccma_hdr(obsno,38)=xRADARobs(jpt,4)
! trlon@hdr
  ccma_hdr(obsno,39)=xRADARobs(jpt,5)

! links from header
! LINKOFFSET(modsurf)@hdr
  ccma_hdr(obsno,40)=obsno-1
! LINKLEN(modsurf)@hdr
  ccma_hdr(obsno,41)=1.0E+00

! statid@hdr REAL(8) string value
  ccma_hdr(obsno,42)=odb_mdi

! LINKOFFSET(conv)@hdr
  ccma_hdr(obsno,43)=0.0E+00
! LINKLEN(conv)@hdr
  ccma_hdr(obsno,44)=0.0E+00

! LINKOFFSET(sat)@hdr
  ccma_hdr(obsno,45)=obsno-1-obsoffset 
! LINKLEN(sat)@hdr
  ccma_hdr(obsno,46)=1.0E+00

! LINKOFFSET(body)@hdr
  ccma_hdr(obsno,47)=offset
! LINKLEN(body)@hdr
  ccma_hdr(obsno,48)=length
! LINKOFFSET(errstat)@hdr
  ccma_hdr(obsno,49)=ccma_hdr(obsno,47) 
! LINKLEN(errstat)@hdr
  ccma_hdr(obsno,50)=ccma_hdr(obsno,48) 
! LINKOFFSET(update_1)@hdr
  ccma_hdr(obsno,51)=ccma_hdr(obsno,47) 
! LINKLEN(update_1)@hdr
  ccma_hdr(obsno,52)=ccma_hdr(obsno,48) 
! LINKOFFSET(update_2)@hdr
  ccma_hdr(obsno,53)=ccma_hdr(obsno,47)
! LINKLEN(update_2)@hdr
  ccma_hdr(obsno,54)=ccma_hdr(obsno,48)
! LINKOFFSET(update_3)@hdr
  ccma_hdr(obsno,55)=ccma_hdr(obsno,47)
! LINKLEN(update_3)@hdr
  ccma_hdr(obsno,56)=ccma_hdr(obsno,48)

  case (2)

! seqno@hdr
  ccma_hdr(obsno,1)=seqn
! groupid@hdr reportype@hdr
  ccma_hdr(obsno,6)=17.0E+00
  ccma_hdr(obsno,7)=16029.0E+0
! obstype, codetype (2, 144) for amdr
  ccma_hdr(obsno,8)=2.0E+00
  ccma_hdr(obsno,9)=144.0E+00
! retrtype@hdr
  ccma_hdr(obsno,11)=5.0E+00
! instrument_type@hdr
  ccma_hdr(obsno,12)=7.0E+00
! stalt(m)
  ccma_hdr(obsno,13)=xAMDRobs(jpt,7)
! date
  ccma_hdr(obsno,14)=vdate
! time
  ccma_hdr(obsno,15)=vtime
! numactiveb@hdr
  ccma_hdr(obsno,21)=length
! sortbox@hdr
  ccma_hdr(obsno,23)=odb_mdi
! areatype@hdr
  ccma_hdr(obsno,24)=1.0E+00

! report_status@hdr
  ccma_hdr(obsno,25)=1.0E+00

! report_rdbflag@hdr
  ccma_hdr(obsno,27)=136348168.0E+00
! lat@hdr
  ccma_hdr(obsno,36)=xAMDRobs(jpt,1)
! lon@hdr
  ccma_hdr(obsno,37)=xAMDRobs(jpt,2)
! trlat@hdr
  ccma_hdr(obsno,38)=xAMDRobs(jpt,3)
! trlon@hdr
  ccma_hdr(obsno,39)=xAMDRobs(jpt,4)

! links from header
! LINKOFFSET(modsurf)@hdr
  ccma_hdr(obsno,40)=obsno-1
! LINKLEN(modsurf)@hdr
  ccma_hdr(obsno,41)=1.0E+00

! statid@hdr REAL(8) string value
  ccma_hdr(obsno,42)=odb_mdi

! LINKOFFSET(conv)@hdr
  ccma_hdr(obsno,43)=obsno-1-obsoffset
! LINKLEN(conv)@hdr
  ccma_hdr(obsno,44)=1.0E+00

! LINKOFFSET(sat)@hdr
  ccma_hdr(obsno,45)=0.0E+00
! LINKLEN(sat)@hdr
  ccma_hdr(obsno,46)=0.0E+00

! LINKOFFSET(body)@hdr
  ccma_hdr(obsno,47)=offset
! LINKLEN(body)@hdr
  ccma_hdr(obsno,48)=length
! LINKOFFSET(errstat)@hdr
  ccma_hdr(obsno,49)=ccma_hdr(obsno,47)
! LINKLEN(errstat)@hdr
  ccma_hdr(obsno,50)=ccma_hdr(obsno,48)
! LINKOFFSET(update_1)@hdr
  ccma_hdr(obsno,51)=ccma_hdr(obsno,47)
! LINKLEN(update_1)@hdr
  ccma_hdr(obsno,52)=ccma_hdr(obsno,48)
! LINKOFFSET(update_2)@hdr
  ccma_hdr(obsno,53)=ccma_hdr(obsno,47)
! LINKLEN(update_2)@hdr
  ccma_hdr(obsno,54)=ccma_hdr(obsno,48)
! LINKOFFSET(update_3)@hdr
  ccma_hdr(obsno,55)=ccma_hdr(obsno,47)
! LINKLEN(update_3)@hdr
  ccma_hdr(obsno,56)=ccma_hdr(obsno,48)

  case default

  write(*,*) 'fill_ccma_header : incorrect obstype=',obstype
  end select

  end subroutine fill_ccma_header

!!!!!!!!!!!!
! SURFACE tabl
!!!!!!!!!!!!

  subroutine fill_ccma_surface(obsno,jpt,obstype)

  implicit none

  integer, intent(in) :: obsno,jpt,obstype

  select case (obstype)

  case (1)

! lsm@modsurf
  ccma_surf(obsno,1)=-odb_mdi
! seaice@modsurf
  ccma_surf(obsno,2)=-odb_mdi
! orography@modsurf (m)
  ccma_surf(obsno,3)=xRADARobs(jpt,1)
! snow_depth@modsurf 
  ccma_surf(obsno,4)=-odb_mdi
! t2m@modsurf
  ccma_surf(obsno,5)=-odb_mdi
! albedo@modsurf
  ccma_surf(obsno,6)=-odb_mdi
! windspeed10m@modsurf 
  ccma_surf(obsno,7)=-odb_mdi
! u10m@modsurf 
  ccma_surf(obsno,8)=-odb_mdi
! v10m@modsurf 
  ccma_surf(obsno,9)=-odb_mdi
! surface_class@modsurf
  ccma_surf(obsno,10)=-odb_mdi
! tsfc@modsurf
  ccma_surf(obsno,11)=-odb_mdi

  case (2)

! lsm@modsurf
  ccma_surf(obsno,1)=xAMDRobs(jpt,6)
! seaice@modsurf
  ccma_surf(obsno,2)=-odb_mdi
! orography@modsurf
  ccma_surf(obsno,3)=xAMDRobs(jpt,5)
! snow_depth@modsurf
  ccma_surf(obsno,4)=-odb_mdi
! t2m@modsurf
  ccma_surf(obsno,5)=-odb_mdi
! albedo@modsurf
  ccma_surf(obsno,6)=-odb_mdi
! windspeed10m@modsurf
  ccma_surf(obsno,7)=-odb_mdi
! u10m@modsurf
  ccma_surf(obsno,8)=-odb_mdi
! v10m@modsurf
  ccma_surf(obsno,9)=-odb_mdi
! surface_class@modsurf
  ccma_surf(obsno,10)=-odb_mdi
! tsfc@modsurf
  ccma_surf(obsno,11)=-odb_mdi

  case default

  write(*,*) 'fill_ccma_surface : incorrect obstype=',obstype
  end select

  end subroutine fill_ccma_surface

!!!!!!!!!!!!!!
! SAT table
!!!!!!!!!!!!!

  subroutine fill_ccma_sat(obsno,jpt,rdseq)

  implicit none

  integer, intent(in) :: obsno,jpt,rdseq

  ccma_sat(obsno,1)=xRADARobs(jpt,7)

! LINKOFFSET(radar_station)@sat INTEGER(4)
  ccma_sat(obsno,28)=rdseq
! LINKLEN(radar_station)@sat
  ccma_sat(obsno,29)=1.0E+00

! LINKOFFSET(radar)@sat
  ccma_sat(obsno,30)=obsno-1
! LINKLEN(radar)@sat
  ccma_sat(obsno,31)=1.0E+00

  end subroutine fill_ccma_sat

!!!!!!!!!!!!!!!!!
! RADAR STATION table
!!!!!!!!!!!!!!!!

  subroutine fill_ccma_radarstation

  implicit none

  integer :: jpt

  do jpt=1,nactiveradars

! ident@radar_station
  ccma_radarstation(jpt,1)=radstatable(jpt,1)
! type@radar_station
  ccma_radarstation(jpt,2)=odb_mdi
! lat@radar_station
  ccma_radarstation(jpt,3)=radstatable(jpt,2)
! lon@radar_station
  ccma_radarstation(jpt,4)=radstatable(jpt,3)
! stalt@radar_station
  ccma_radarstation(jpt,5)=radstatable(jpt,4)
! antenht@radar_station
  ccma_radarstation(jpt,6)=0.0E+00
! beamwidth@radar_station
  ccma_radarstation(jpt,7)=radstatable(jpt,5)
! frequency@radar_station
  ccma_radarstation(jpt,8)=5600000000.0E+00

  enddo

  end subroutine fill_ccma_radarstation


!!!!!!!!!!!!!!!
! RADAR table
!!!!!!!!!!!!!!!

  subroutine fill_ccma_radar(obsno,offset,length)

  implicit none

  integer, intent(in) :: obsno,offset,length

! LINKOFFSET(radar_body)@radar
  ccma_radar(obsno,33)=offset
! LINKLEN(radar_body)@radar
  ccma_radar(obsno,34)=length

  end subroutine fill_ccma_radar

!!!!!!!!!!!!!!!!!!
! BODY table
!!!!!!!!!!!!!!!!!!

  subroutine fill_ccma_body(datsq,jpt,jpt2,obstype)

  implicit none

  integer, intent(in) :: datsq,jpt,jpt2,obstype
  integer :: ii

  select case (obstype)

  case (1)
  ccma_body(datsq,1)=datsq
! obsvalue@body
  ccma_body(datsq,2)=xRADARdata(jpt,jpt2,2)
! varno@body
  ccma_body(datsq,3)=xRADARdata(jpt,jpt2,1)
! vertco_type@body
  if ( xRADARdata(jpt,jpt2,3) /= 2.0 .and. xRADARdata(jpt,jpt2,3) /= 1.0 ) then
  write(nout(myproc),*) 'datsq=',datsq
  write(nout(myproc),*) 'jpt=',jpt
  write(nout(myproc),*) 'jpt2=',jpt2
  do ii=1,15
  write(nout(myproc),*) 'xRADARdata(jpt,jpt2,',ii,')=',xRADARdata(jpt,jpt2,ii)
  enddo 
  call flush(nout(myproc))
  CALL abort 
  endif
  ccma_body(datsq,4)=xRADARdata(jpt,jpt2,3)
! vertco_reference_1@body (Pa)
  ccma_body(datsq,5)=xRADARdata(jpt,jpt2,4)
! vertco_reference_2@body (m a.m.s.l)
  ccma_body(datsq,6)=xRADARdata(jpt,jpt2,5)

! datum_status@body
  ccma_body(datsq,8)=1.0E+00

! an_depar@body
  ccma_body(datsq,18)=xRADARdata(jpt,jpt2,6)
! fg_depart@body
  ccma_body(datsq,19)=xRADARdata(jpt,jpt2,6)
! actual_depar@body REAL(8)
  ccma_body(datsq,20)=-odb_mdi
! VarQC (not used)
  ccma_body(datsq,21)=-odb_mdi
  ccma_body(datsq,22)=-odb_mdi
  ccma_body(datsq,23)=-odb_mdi
! mf_vertco_type@body
  ccma_body(datsq,30)=2.0E+00

  case(2)

  ccma_body(datsq,1)=datsq
! obsvalue@body
  ccma_body(datsq,2)=xAMDRdata(jpt,jpt2,2)
! varno@body
  ccma_body(datsq,3)=xAMDRdata(jpt,jpt2,1)
! vertco_type@body
  ccma_body(datsq,4)=1.0E+00
! vertco_reference_1@body (Pa)
  ccma_body(datsq,5)=xAMDRdata(jpt,jpt2,3)
! vertco_reference_2@body (m a.m.s.l)
  ccma_body(datsq,6)=xAMDRdata(jpt,jpt2,4)

! datum_status@body
  ccma_body(datsq,8)=1.0E+00

! an_depar@body
  ccma_body(datsq,18)=xAMDRdata(jpt,jpt2,5)
! fg_depart@body
  ccma_body(datsq,19)=xAMDRdata(jpt,jpt2,5)
! actual_depar@body REAL(8)
  ccma_body(datsq,20)=-odb_mdi
! VarQC (not used)
  ccma_body(datsq,21)=-odb_mdi
  ccma_body(datsq,22)=-odb_mdi
  ccma_body(datsq,23)=-odb_mdi
! mf_vertco_type@body
  ccma_body(datsq,30)=2.0E+00

  case default
  write(*,*) 'fill_ccma_body : incorrect obstype=',obstype

  end select

  end subroutine fill_ccma_body

!!!!!!!!!!!!!!!
! RADAR BODY
!!!!!!!!!!!!!!! 

  subroutine fill_ccma_radarbody(datsq,jpt,jpt2)

  implicit none

  integer, intent(in) :: datsq,jpt,jpt2

! flgdyn@radar_body
  ccma_radarbody(datsq,1)=xRADARdata(jpt,jpt2,9)
! time@radar_body
  ccma_radarbody(datsq,2)=vtime
! distance@radar_body
  ccma_radarbody(datsq,3)=xRADARdata(jpt,jpt2,10)
! elevation@radar_body
  ccma_radarbody(datsq,4)=xRADARdata(jpt,jpt2,11)
! azimuth@radar_body
  ccma_radarbody(datsq,8)=xRADARdata(jpt,jpt2,12)
!
! q_1@radar_body
  ccma_radarbody(datsq,12)=xRADARdata(jpt,jpt2,13)
! q_2@radar_body
  ccma_radarbody(datsq,13)=xRADARdata(jpt,jpt2,14)
! q_1dv@radar_body
  ccma_radarbody(datsq,15)=xRADARdata(jpt,jpt2,15)

  end subroutine fill_ccma_radarbody 

!!!!!!!!!!!!!!
! ERRSTAT table
!!!!!!!!!!!!!

  subroutine fill_ccma_errstat(datsq,jpt,jpt2,obstype) 

  implicit none

  integer, intent(in) :: datsq,jpt,jpt2,obstype 

  select case (obstype)

  case(1)

! final_obs_error@errstat
  ccma_errstat(datsq,1)=xRADARdata(jpt,jpt2,7)

! obs_error@errstat
  ccma_errstat(datsq,2)=xRADARdata(jpt,jpt2,7)

! fg_error@errstat
  ccma_errstat(datsq,5)=xRADARdata(jpt,jpt2,8)

  case(2)

! final_obs_error@errstat
  ccma_errstat(datsq,1)=xAMDRdata(jpt,jpt2,6)

! obs_error@errstat
  ccma_errstat(datsq,2)=xAMDRdata(jpt,jpt2,6)

! fg_error@errstat
  ccma_errstat(datsq,5)=xAMDRdata(jpt,jpt2,7)

  case default
  write(*,*) 'fill_ccma_errstat : incorrect obstype=',obstype

  end select

  end subroutine fill_ccma_errstat

!!!!!!!!!!!!
! UPDT table
!!!!!!!!!!!!!!

  subroutine fill_ccma_update(datsq,jpt,jpt2,obstype)

  implicit none

  integer, intent(in) :: datsq,jpt,jpt2,obstype

  select case (obstype)

  case (1)

! hires@update_1 = fg_depart@body
  ccma_updt1(datsq,1)=xRADARdata(jpt,jpt2,6)
! rest missing
  ccma_updt1(datsq,2:6)=-odb_mdi

  case (2)

! hires@update_1 = fg_depart@body
  ccma_updt1(datsq,1)=xAMDRdata(jpt,jpt2,5)
  ccma_updt1(datsq,2:6)=-odb_mdi

  case default
  write(*,*) 'fill_ccma_update : incorrect obstype=',obstype

  end select
 
  end subroutine fill_ccma_update

!!!!!!!!!!!!!!!!!!!
! CONV TABLE 
!!!!!!!!!!!!!!!!!!!

  subroutine fill_ccma_conv(obsno,offset,length)

  implicit none

  integer, intent(in) :: obsno,offset,length

! LINKOFFSET(conv_body)@conv
  ccma_conv(obsno,8)=offset
! LINKLEN(radar_body)@radar
  ccma_conv(obsno,9)=length

  ccma_conv(obsno,1:7)=-odb_mdi

  end subroutine fill_ccma_conv
