      SUBROUTINE RadarObsProc
      
      use mod_kons, only : jprb, jpim, RG, missing, RA, ZD2R, ZR2D, RPI 
      use mod_luio, only : nout
      use mod_domain, only : nlevmod

      use mod_radar, only : wmoid, imn, imx, jmn, jmx, idim, jdim, kmn, kmx, kdim, &
      & ALTBEAMSCAN, OBSDOWSCAN, MODDOWSCAN, OBSREFSCAN, &
      & radarelev,radarbeamw,radarlat,radarlon,radaralt, rdnam 
 
      use mod_flds, only :  PUF5o, PVF5o, PUF5, PVF5, PORO, PGEOPF5, PGEOPH5, PPRESF5, LATGP, LONGP
      use mod_obs, only : sigmaVR, lthinningWNDMask, mxRADARobs, mxRADARdata, nRADARdata, xRADARobs, xRADARdata, nRADARobs
      use mod_nml, only : nscans
      use mod_mpi, only : myproc

      implicit none

! xRADARobs
!
!  1 = orography@modsurf REAL(8) pk9real
!  2 = lat@hdr REAL(8) pk9real
!  3 = lon@hdr REAL(8) pk9real
!  4 = trlat@hdr REAL(8) pk9real
!  5 = trlon@hdr REAL(8) pk9real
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

      integer :: idatum1, idatum, obscnt, obscntz, obscntdow
      integer :: idatum_dow, idatum_ref
      integer :: i, j, k, isc, gpx, gpy ,gpz
      logical :: lverbose
      real(kind=JPRB) :: maxdist, cosalpha, zdist, beta, zdlon, zdlat, aux, zazim, result
      integer :: nrstmodlev

! local

  obscnt=0

  obscntz=0
  obscntdow=0

  idatum_ref=0
  idatum_dow=0

!!!!!!!!!!!!
!!
  write(nout(myproc),*) 'RadarObsProc: '//trim(adjustl(rdnam))//' running for ',count(lthinningWNDMask),' Radar observations '

  do i=1,idim,1
  do j=1,jdim,1

  if ( .not.lthinningWNDMask(i,j) ) cycle

  gpx=imn+(i-1)
  gpy=jmn+(j-1)

  idatum1=0
  idatum1= count ( OBSREFSCAN(i,j,1:nscans) /= missing ) 
  if ( idatum1 > 0 ) obscntz=obscntz+1
  idatum1= idatum1 * 2

  idatum1= count ( OBSDOWSCAN(i,j,1:nscans) /= missing ) + idatum1  
  if ( count ( OBSDOWSCAN(i,j,1:nscans) /= missing ) > 0 ) obscntdow=obscntdow+1

  if ( idatum1 > mxRADARdata .or. idatum1 <= 0 ) then
  write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' idatum > mxRADARdata .or. idatum <= 0 idatum=',idatum1,&
  ' mxRADARdata=',mxRADARdata
  write(*,*) 'RadarObsProc: (i,j)=',i,j
  write(*,*) 'RadarObsProc: OBSREFSCAN=',(OBSREFSCAN(i,j,isc),isc=1,nscans)
  write(*,*) 'RadarObsProc: OBSDOWSCAN=',(OBSDOWSCAN(i,j,isc),isc=1,nscans)
  CALL abort 
  endif

  obscnt=obscnt + 1

  if ( obscnt > mxRADARobs ) then
  write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' obscnt > mxRADARobs'
  CALL abort 
  endif

  idatum=0

  do isc=1,nscans

      maxdist=10000.
      nrstmodlev=-1

      do gpz=nlevmod,1,-1
      if ( abs(ALTBEAMSCAN(i,j,isc)-PGEOPF5(i,j,gpz)/RG) < maxdist ) then
      maxdist=abs(ALTBEAMSCAN(i,j,isc)-PGEOPF5(i,j,gpz)/RG)
      nrstmodlev=gpz 
      endif
      enddo

      if ( nrstmodlev < 0 .or. nrstmodlev > nlevmod ) then
      write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' nrstmodlev < 0 .or. nrstmodlev > nlevmod nrstmodlev=',nrstmodlev
      CALL abort 
      endif 

! ds calculation consistent with ALTBEAM calculation in io/rdradar.f90 

      cosalpha = cos(LATGP(i,j)*ZD2R)*cos(radarlat*ZD2R)*cos((LONGP(i,j)-radarlon)*ZD2R) + sin(LATGP(i,j)*ZD2R)*sin(radarlat*ZD2R)
      beta = RPI/2.0 - acos(cosalpha) - radarelev(isc)*ZD2R

!      zdist = (REFF + radaralt) * sqrt( 1 - cosalpha**2 )/sin(beta)

      zdist= ( RA + ALTBEAMSCAN(i,j,isc) ) * sin(acos(cosalpha)) / cos(radarelev(isc)*ZD2R) ! in meters

! azimuth calculation as in DOPPL obop

      zdlon=(LONGP(i,j) - radarlon)*ZD2R
      zdlat=(LATGP(i,j) - radarlat)*ZD2R

      aux=SQRT(zdlon**2+zdlat**2)

      IF(aux > 0.) THEN
      IF(zdlat >= 0.) zazim=ASIN(zdlon/aux)
      IF(zdlat < 0.)  zazim=RPI-ASIN(zdlon/aux)
      ELSE
      zazim = 0.
      ENDIF

!
!! Reflectivity + Pseudo RH
!

  IF ( OBSREFSCAN(i,j,isc) /= missing ) THEN

  idatum=idatum + 1
  if ( idatum > mxRADARdata ) then
  write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' idatum > mxRADARdata(1)'
  CALL abort 
  endif

  idatum_ref=idatum_ref+1
  xRADARdata(obscnt,idatum,1)=192
  xRADARdata(obscnt,idatum,2)=10.0*LOG10(OBSREFSCAN(i,j,isc))   
  xRADARdata(obscnt,idatum,3)=2
  xRADARdata(obscnt,idatum,4)=PPRESF5(i,j,nrstmodlev) 
  xRADARdata(obscnt,idatum,5)=ALTBEAMSCAN(i,j,isc)
! fg depart
  xRADARdata(obscnt,idatum,6)=missing 
! Z obs error
  xRADARdata(obscnt,idatum,7)=5.0 
! Z mod error
  xRADARdata(obscnt,idatum,8)=100.0
! rainy ? 
  xRADARdata(obscnt,idatum,9)=missing
  xRADARdata(obscnt,idatum,10)=zdist        ! in meters
  xRADARdata(obscnt,idatum,11)=radarelev(isc) ! in degrees
  xRADARdata(obscnt,idatum,12)=zazim*ZR2D   ! in degrees

! pseudo stuff ( not necessary, eventually transfer pseudo obs to the next batch ) 
  xRADARdata(obscnt,idatum,13)=missing
  xRADARdata(obscnt,idatum,14)=missing
  xRADARdata(obscnt,idatum,15)=missing

  idatum=idatum+1
  if ( idatum > mxRADARdata ) then
  write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' idatum > mxRADARdata(2)'
  CALL abort 
  endif

  xRADARdata(obscnt,idatum,1)=29
  xRADARdata(obscnt,idatum,2)=missing
  xRADARdata(obscnt,idatum,3)=1
  xRADARdata(obscnt,idatum,4)=PPRESF5(i,j,nrstmodlev)
  xRADARdata(obscnt,idatum,5)=ALTBEAMSCAN(i,j,isc)
! fg depart
  xRADARdata(obscnt,idatum,6)=missing
! rh obs error
  xRADARdata(obscnt,idatum,7)=0.33
! rh mod error
  xRADARdata(obscnt,idatum,8)=0.1
! rainy
  xRADARdata(obscnt,idatum,9)=missing
  xRADARdata(obscnt,idatum,10)=zdist        ! in meters
  xRADARdata(obscnt,idatum,11)=radarelev(isc) ! in degrees
  xRADARdata(obscnt,idatum,12)=zazim*ZR2D   ! in degrees

! pseudo stuff ( actually not used )
  xRADARdata(obscnt,idatum,13)=missing
  xRADARdata(obscnt,idatum,14)=missing
  xRADARdata(obscnt,idatum,15)=missing

  ENDIF

!
!! DOW 
!

  IF ( OBSDOWSCAN(i,j,isc) /= missing ) THEN

  idatum=idatum + 1
  if ( idatum > mxRADARdata ) then
  write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' idatum > mxRADARdata(3)'
  CALL abort 
  endif

! PUF5, PVF5 already FA corrected !!!

  lverbose=.FALSE.
  call MFdopplsim(wmoid,radarlon,radarlat,radaralt,0.0_JPRB,radarbeamw,&
                  & zdist,radarelev(isc),LONGP(i,j),LATGP(i,j),&
                  & nlevmod,PUF5(i,j,1:nlevmod),PVF5(i,j,1:nlevmod),PGEOPH5(i,j,0:nlevmod),&
                  & result,lverbose)

  idatum_dow=idatum_dow + 1
  xRADARdata(obscnt,idatum,1)=195
  xRADARdata(obscnt,idatum,2)=OBSDOWSCAN(i,j,isc)
  xRADARdata(obscnt,idatum,3)=2
  xRADARdata(obscnt,idatum,4)=PPRESF5(i,j,nrstmodlev)
  xRADARdata(obscnt,idatum,5)=ALTBEAMSCAN(i,j,isc)

! fg depart
  xRADARdata(obscnt,idatum,6)=OBSDOWSCAN(i,j,isc) - result

! DOW obs error
  xRADARdata(obscnt,idatum,7)=sigmaVR
! DOW mod error
  xRADARdata(obscnt,idatum,8)=sigmaVR
! 
  xRADARdata(obscnt,idatum,9)=missing
  xRADARdata(obscnt,idatum,10)=zdist        ! in meters
  xRADARdata(obscnt,idatum,11)=radarelev(isc) ! in degrees
  xRADARdata(obscnt,idatum,12)=zazim*ZR2D   ! in degrees

!! use xRADARdata(obscnt,idatum,13:14) to keep the incrementS (might be eventually used for diagnostics)

  lverbose=.FALSE.
  call MFdopplsim(wmoid,radarlon,radarlat,radaralt,0.0_JPRB,radarbeamw,&
                  & zdist,radarelev(isc),LONGP(i,j),LATGP(i,j),&
                  & nlevmod,PUF5o(i,j,1:nlevmod),PVF5o(i,j,1:nlevmod),PGEOPH5(i,j,0:nlevmod),&
                  & result,lverbose)

  xRADARdata(obscnt,idatum,13)=xRADARdata(obscnt,idatum,6)
  xRADARdata(obscnt,idatum,14)=OBSDOWSCAN(i,j,isc) - result 
  xRADARdata(obscnt,idatum,15)=missing

  ENDIF

  enddo ! on scans

  if ( idatum /= idatum1 ) then
  write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' idatum /= idatum1 ?' 
  CALL abort 
  endif

  nRADARdata(obscnt)=idatum 

  xRADARobs(obscnt,1)=PORO(i,j)/RG
  xRADARobs(obscnt,2)=LATGP(i,j)*ZD2R
  xRADARobs(obscnt,3)=LONGP(i,j)*ZD2R
  xRADARobs(obscnt,4)=gpy
  xRADARobs(obscnt,5)=gpx
  xRADARobs(obscnt,6)=radaralt
  xRADARobs(obscnt,7)=wmoid
  xRADARobs(obscnt,8)=radarlat
  xRADARobs(obscnt,9)=radarlon
  xRADARobs(obscnt,10)=radarbeamw

  enddo
  enddo ! on idim, jdim

  nRADARobs = obscnt
  
  write(nout(myproc),*) 'RadarObsProc: '//trim(adjustl(rdnam))//' obscnt=',nRADARobs,' obscntz=',obscntz,' obscntdow=',obscntdow 
  write(nout(myproc),*) 'RadarObsProc: '//trim(adjustl(rdnam))//'           idatum_ref=',idatum_ref,' idatum_dow=',idatum_dow

  if ( nRADARobs /= count(lthinningWNDMask) ) then
  write(*,*) 'RadarObsProc: '//trim(adjustl(rdnam))//' nRADARobs /= count(lthinningWNDMask) '
  CALL abort 
  endif

  do i=1,nRADARobs
  write(nout(myproc),'(A,I5.5,A,I1.1,A,9(X,F5.1))') 'RadarObsProc: '//trim(adjustl(rdnam))//' jobs=',i,' ndata= ',nRADARdata(i),&
  &' varno=',(xRADARdata(i,j,1),j=1,nRADARdata(i))
!  if ( i == 7 ) then
!  write(nout(myproc),*) 'nRADARdata(',i,')=',nRADARdata(i)
!  do j=1,10
!  write(nout(myproc),*) 'xRADARobs(',i,' ',j,')=',xRADARobs(i,j) 
!  enddo
!  endif
  enddo

  END SUBROUTINE RadarObsProc 
