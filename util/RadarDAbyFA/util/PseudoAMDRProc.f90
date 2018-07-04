      SUBROUTINE PseudoAMDRProc(cmode)
      
      use mod_kons, only : missing, zd2r, RG 
      use mod_luio, only : nout 
      use mod_domain, only : nlevmod
      use mod_radar, only : imn, imx, jmn, jmx, idim, jdim, kmn, kmx, kdim, rdnam, lradarmask
      use mod_flds, only :  PORO, PGEOPF5, PPRESF5, LATGP, LONGP, PUF5, PVF5, PTF5, PQF5, PRH, &
                                  PUF5o, PVF5o, PTF5o, PQF5o, PRHo, sigVR, sigT, sigQ, sigRH, HEIGHT_HL 
      use mod_obs, only : nAMDRobs,  mxAMDRobs, mxAMDRdata, xAMDRobs, xAMDRdata,  nAMDRdata, &
                        lthinningWNDMask, lthinningREFMask, sigmaVRo, sigmaT, sigmaQ, sigmaRH, vthin, hthin, wobs 

      use mod_radarobop, only : HRADAROBOP
      use mod_nml, only : lhydro
      use mod_mpi, only : myproc

      implicit none

      character(len=1), intent(in) :: cmode 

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

      integer :: idatumw, idatumq, idatumt, idatumrh, idatum, obscnt, obscnt0, jobs
      integer :: i, j, k, gpx, gpy, gpz, icnt, pos1(1), pos2(1), dpos, kk 
      integer :: i_left, i_right, isc_lf, isc_rg
      logical, allocatable :: vlist(:)

! local
  obscnt=nAMDRobs
  obscnt0=obscnt

  idatumw=0
  idatumt=0
  idatumq=0
  idatumrh=0

!!!!!!!!!!!!
!!
  write(nout(myproc),'(A)') 'PseudoAMDRProc:Running for radar '//trim(adjustl(rdnam))//' mode='//cmode
  write(nout(myproc),'(A,I2.2,A,I2.2,A,F3.1,A,F3.1)') 'PseudoAMDRProc: hthin=',hthin,' vthin=',vthin,' wobs=',wobs,' wfg=',1.0-wobs


  SELECT CASE (cmode)

!!!!!!!!!!!!!!!!!!
! ODB on Model Levels
!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!

  CASE ('A')

  if ( wobs < 0 ) then
  write(*,*) 'Errorneous option wobs<0 and ODB on Model levels'
  CALL abort 
  endif

  do i=1,idim
  do j=1,jdim

  if ( .not.lthinningWNDMask(i,j) .and. .not.lthinningREFMask(i,j) ) cycle

  gpx=imn+(i-1)
  gpy=jmn+(j-1)

  do k=20,nlevmod,vthin

  if ( PGEOPF5(i,j,k)/RG > HEIGHT_HL(kmn) .or. PGEOPF5(i,j,k)/RG < HEIGHT_HL(kmx) ) cycle
 
  obscnt=obscnt+1

  if ( obscnt > mxAMDRobs ) then
  write(*,*) 'PseudoAMDRProc: '//trim(adjustl(rdnam))//' obscnt > mxAMDRobs '
  CALL abort 
  endif

  xAMDRobs(obscnt,1)=LATGP(i,j)*zd2r
  xAMDRobs(obscnt,2)=LONGP(i,j)*zd2r 
  xAMDRobs(obscnt,3)=gpy
  xAMDRobs(obscnt,4)=gpx
  xAMDRobs(obscnt,5)=PORO(i,j)/RG
! lsm
  xAMDRobs(obscnt,6)=0.0E+00
  if ( PORO(i,j)/RG > 1.0 ) xAMDRobs(obscnt,6)=1.0E+00
! stalt
  xAMDRobs(obscnt,7)=PGEOPF5(i,j,k)/RG

  idatum=0

  IF ( lthinningWNDMask(i,j) ) THEN 

  idatum=idatum + 1
  idatumw=idatumw + 1 
  xAMDRdata(obscnt,idatum,1)=3.0E+00

! obsvalue
  xAMDRdata(obscnt,idatum,2)=PUF5(i,j,k)-PUF5o(i,j,k)

  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,k)
  xAMDRdata(obscnt,idatum,4)=PGEOPF5(i,j,k)/RG

! ob -fq = ob ( fg= 0!) 
  xAMDRdata(obscnt,idatum,5)=PUF5(i,j,k)-PUF5o(i,j,k)

! obs error ( error here: sigVR is on horizontal model levels! )
!  xAMDRdata(obscnt,idatum,6)=sigmaVRo*( sigVR(k)/maxval(sigVR(20:nlevmod)) )
  xAMDRdata(obscnt,idatum,6)=sigmaVRo*wobs
! fg error
!  xAMDRdata(obscnt,idatum,7)=sigmaVRo*( sigVR(k)/maxval(sigVR(20:nlevmod)) ) 
  xAMDRdata(obscnt,idatum,7)=sigmaVRo*(1.0-wobs)

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort
  endif

  xAMDRdata(obscnt,idatum,1)=4.0E+00
  xAMDRdata(obscnt,idatum,2)=PVF5(i,j,k)-PVF5o(i,j,k)

  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,k)
  xAMDRdata(obscnt,idatum,4)=PGEOPF5(i,j,k)/RG

! ob - fg = ob ( fg = 0 !)
  xAMDRdata(obscnt,idatum,5)=PVF5(i,j,k)-PVF5o(i,j,k) 

! obs error 
!  xAMDRdata(obscnt,idatum,6)=sigmaVRo * ( sigVR(k)/maxval(sigVR(20:nlevmod)) ) 
  xAMDRdata(obscnt,idatum,6)=sigmaVRo*wobs
! fg error
!  xAMDRdata(obscnt,idatum,7)=sigmaVRo * ( sigVR(k)/maxval(sigVR(20:nlevmod)) )
  xAMDRdata(obscnt,idatum,7)=sigmaVRo*(1.0-wobs)

  ENDIF

  IF ( lthinningREFMask(i,j) .and. lhydro ) THEN 

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort
  endif

  idatumrh=idatumrh + 1
  xAMDRdata(obscnt,idatum,1)=29.0E+00
  xAMDRdata(obscnt,idatum,2)=PRH(i,j,k)-PRHo(i,j,k)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,k)
  xAMDRdata(obscnt,idatum,4)=PGEOPF5(i,j,k)/RG
  xAMDRdata(obscnt,idatum,5)=PRH(i,j,k)-PRHo(i,j,k)
!  xAMDRdata(obscnt,idatum,6)=sigmaRH * ( sigRH(k)/maxval(sigRH(20:nlevmod)) )
  xAMDRdata(obscnt,idatum,6)=sigmaRH*wobs
!  xAMDRdata(obscnt,idatum,7)=sigmaRH * ( sigRH(k)/maxval(sigRH(20:nlevmod)) )
  xAMDRdata(obscnt,idatum,7)=sigmaRH*(1.0-wobs)

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort
  endif

  idatumt=idatumt + 1
  xAMDRdata(obscnt,idatum,1)=2.0E+00
  xAMDRdata(obscnt,idatum,2)=PTF5(i,j,k)-PTF5o(i,j,k)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,k)
  xAMDRdata(obscnt,idatum,4)=PGEOPF5(i,j,k)/RG
  xAMDRdata(obscnt,idatum,5)=PTF5(i,j,k)-PTF5o(i,j,k)
!  xAMDRdata(obscnt,idatum,6)=sigmaT * ( sigT(k)/maxval(sigT(20:nlevmod)) )
  xAMDRdata(obscnt,idatum,6)=sigmaT*wobs
!  xAMDRdata(obscnt,idatum,7)=sigmaT * ( sigT(k)/maxval(sigT(20:nlevmod)) ) 
  xAMDRdata(obscnt,idatum,7)=sigmaT*(1.0-wobs)

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort 
  endif

  idatumq=idatumq + 1
  xAMDRdata(obscnt,idatum,1)=7.0E+00
  xAMDRdata(obscnt,idatum,2)=PQF5(i,j,k)-PQF5o(i,j,k)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,k)
  xAMDRdata(obscnt,idatum,4)=PGEOPF5(i,j,k)/RG
  xAMDRdata(obscnt,idatum,5)=PQF5(i,j,k)-PQF5o(i,j,k)
!  xAMDRdata(obscnt,idatum,6)=sigmaQ * ( sigQ(k)/maxval(sigQ(20:nlevmod)) ) 
  xAMDRdata(obscnt,idatum,6)=sigmaQ*wobs
!  xAMDRdata(obscnt,idatum,7)=sigmaQ * ( sigQ(k)/maxval(sigQ(20:nlevmod)) ) 
  xAMDRdata(obscnt,idatum,7)=sigmaQ*(1.0-wobs)

  ENDIF

  nAMDRdata(obscnt)=idatum

  enddo ! on k
  enddo  
  enddo ! on (i,j)

!!!!!!!!!!!!!!!!!!
! ODB on Horizontal Levels
!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!

  CASE ('B')

  if ( allocated(vlist) ) deallocate(vlist)

  allocate ( vlist(1:kdim) )

!
  do i=1,idim
  do j=1,jdim

  if ( .not.lthinningWNDMask(i,j) .and. .not.lthinningREFMask(i,j) ) cycle

  gpx=imn+(i-1)
  gpy=jmn+(j-1)

  vlist=.FALSE.
  where ( HRADAROBOP(i,j,:,1) > epsilon(missing) ) vlist=.TRUE.
  pos1=-1
  if ( count(vlist) > 0 ) pos1=maxloc(HRADAROBOP(i,j,:,1),vlist)

  vlist=.FALSE.
  where ( HRADAROBOP(i,j,:,2) > epsilon(missing) ) vlist=.TRUE.
  pos2=-1
  if ( count(vlist) > 0 ) pos2=maxloc(HRADAROBOP(i,j,:,2))

  if ( pos1(1) < 0 .and. pos2(1) < 0 ) cycle

  if ( pos1(1) < 0 ) then
  i_left=pos2(1)
  isc_lf=2
  i_right=pos2(1)
  isc_rg=2
  dpos=0
  elseif ( pos2(1) < 0 ) then
  i_left=pos1(1)
  isc_lf=1
  i_right=pos1(1)
  isc_rg=1
  dpos=0
  else
  i_left=pos1(1)
  isc_lf=1
  i_right=pos2(1)
  isc_rg=2
  dpos=(pos2(1) - pos1(1))/vthin
  endif

  if ( dpos < 0 ) then
  write(*,*) 'PseudoAMDRProc: dpos < 0 i,j=',i,j,' pos1,pos2=',pos1(1),pos2(1)
  CALL abort 
  endif

  vlist=.FALSE.

  do k=i_left,1,-vthin
  if ( HRADAROBOP(i,j,k,isc_lf) <  HRADAROBOP(i,j,i_left,isc_lf)*0.1 ) cycle
  vlist(k)=.TRUE.
  enddo
  do k=i_right,kdim,vthin
  if ( HRADAROBOP(i,j,k,isc_rg) <  HRADAROBOP(i,j,i_right,isc_rg)*0.1 ) cycle
  vlist(k)=.TRUE.
  enddo

  do k=1,dpos
  kk=pos1(1) + ((pos2(1)-pos1(1))/(dpos+1)) * k
  vlist(kk)=.TRUE.
  enddo
 
  do k=1,kdim

  if ( .not.vlist(k) ) cycle

  gpz=k+kmn-1
  obscnt=obscnt+1

  if ( obscnt > mxAMDRobs ) then
  write(*,*) 'PseudoAMDRProc: '//trim(adjustl(rdnam))//' obscnt > mxAMDRobs '
  CALL abort
  endif

  xAMDRobs(obscnt,1)=LATGP(i,j)*zd2r
  xAMDRobs(obscnt,2)=LONGP(i,j)*zd2r
  xAMDRobs(obscnt,3)=gpy
  xAMDRobs(obscnt,4)=gpx
  xAMDRobs(obscnt,5)=PORO(i,j)/RG
! lsm
  xAMDRobs(obscnt,6)=0.0E+00
  if ( PORO(i,j)/RG > 1.0 ) xAMDRobs(obscnt,6)=1.0E+00
! stalt
  xAMDRobs(obscnt,7)=HEIGHT_HL(gpz)

  idatum=0

  IF ( lthinningWNDMask(i,j) ) THEN

  idatum=idatum + 1
  idatumw=idatumw + 1
  xAMDRdata(obscnt,idatum,1)=3.0E+00

! obsvalue
  xAMDRdata(obscnt,idatum,2)=PUF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,4)=HEIGHT_HL(gpz)

! ob -fq = ob ( fg= 0!)
  xAMDRdata(obscnt,idatum,5)=PUF5(i,j,gpz) 

  if ( wobs < 0 ) then
! obs error
  xAMDRdata(obscnt,idatum,6)=sigmaVRo*( sigVR(gpz)/maxval(sigVR(kmn:kmx)) )
! fg error
  xAMDRdata(obscnt,idatum,7)=sigmaVRo*( sigVR(gpz)/maxval(sigVR(kmn:kmx)) )
  else
  xAMDRdata(obscnt,idatum,6)=sigmaVRo*wobs
  xAMDRdata(obscnt,idatum,7)=sigmaVRo*(1.0-wobs)
  endif

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort
  endif

  xAMDRdata(obscnt,idatum,1)=4.0E+00
  xAMDRdata(obscnt,idatum,2)=PVF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,4)=HEIGHT_HL(gpz) 

! ob - fg = ob ( fg = 0 !)
  xAMDRdata(obscnt,idatum,5)=PVF5(i,j,gpz)

  if ( wobs < 0 ) then
! obs error
  xAMDRdata(obscnt,idatum,6)=sigmaVRo * ( sigVR(gpz)/maxval(sigVR(kmn:kmx)) )
! fg error
  xAMDRdata(obscnt,idatum,7)=sigmaVRo * ( sigVR(gpz)/maxval(sigVR(kmn:kmx)) )
  else
  xAMDRdata(obscnt,idatum,6)=sigmaVRo*wobs
  xAMDRdata(obscnt,idatum,7)=sigmaVRo*(1.0-wobs)
  endif

  ENDIF

  IF ( lthinningREFMask(i,j) .and. lhydro ) THEN

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort
  endif

  idatumrh=idatumrh + 1
  xAMDRdata(obscnt,idatum,1)=29.0E+00
  xAMDRdata(obscnt,idatum,2)=PRH(i,j,gpz)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,4)=HEIGHT_HL(gpz)
  xAMDRdata(obscnt,idatum,5)=PRH(i,j,gpz)

  if ( wobs < 0 ) then
  xAMDRdata(obscnt,idatum,6)=sigmaRH * ( sigRH(gpz)/maxval(sigRH(kmn:kmx)) )
  xAMDRdata(obscnt,idatum,7)=sigmaRH * ( sigRH(gpz)/maxval(sigRH(kmn:kmx)) )
  else
  xAMDRdata(obscnt,idatum,6)=sigmaRH*wobs
  xAMDRdata(obscnt,idatum,7)=sigmaRH*(1.0-wobs)
  endif

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort
  endif

  idatumt=idatumt + 1
  xAMDRdata(obscnt,idatum,1)=2.0E+00
  xAMDRdata(obscnt,idatum,2)=PTF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,4)=HEIGHT_HL(gpz)
  xAMDRdata(obscnt,idatum,5)=PTF5(i,j,gpz)
  if ( wobs < 0 ) then
  xAMDRdata(obscnt,idatum,6)=sigmaT * ( sigT(gpz)/maxval(sigT(kmn:kmx)) )
  xAMDRdata(obscnt,idatum,7)=sigmaT * ( sigT(gpz)/maxval(sigT(kmn:kmx)) )
  else
  xAMDRdata(obscnt,idatum,6)=sigmaT*wobs
  xAMDRdata(obscnt,idatum,7)=sigmaT*(1.0-wobs)
  endif

  idatum=idatum + 1
  if ( idatum > mxAMDRdata ) then
  write(*,*) 'PseudoAMDRProc: idatum > mxAMDRdata'
  CALL abort
  endif

  idatumq=idatumq + 1
  xAMDRdata(obscnt,idatum,1)=7.0E+00
  xAMDRdata(obscnt,idatum,2)=PQF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,3)=PPRESF5(i,j,gpz)
  xAMDRdata(obscnt,idatum,4)=HEIGHT_HL(gpz)
  xAMDRdata(obscnt,idatum,5)=PQF5(i,j,gpz)
  if ( wobs < 0 ) then
  xAMDRdata(obscnt,idatum,6)=sigmaQ * ( sigQ(gpz)/maxval(sigQ(kmn:kmx)) )
  xAMDRdata(obscnt,idatum,7)=sigmaQ * ( sigQ(gpz)/maxval(sigQ(kmn:kmx)) )
  else
  xAMDRdata(obscnt,idatum,6)=sigmaQ*wobs
  xAMDRdata(obscnt,idatum,7)=sigmaQ*(1.0-wobs)
  endif
  ENDIF

  nAMDRdata(obscnt)=idatum

  enddo ! on k
  enddo
  enddo ! on (i,j)

  END SELECT

  nAMDRobs=obscnt 

  write(nout(myproc),*) 'PseudoAMDRProc: '//trim(adjustl(rdnam))//' obscnt=',nAMDRobs
  write(nout(myproc),*) 'PseudoAMDRProc: '//trim(adjustl(rdnam))//' idatumw=',idatumw,' idatumt=',idatumt,' idatumq=',idatumq,&
  ' idatumrh=',idatumrh

  do i=obscnt0+1,nAMDRobs
  write(nout(myproc),'(A,I5.5,A,I1.1,A,6(X,F5.1))') 'PseudoAMDRProc: '//trim(adjustl(rdnam))//' jobs=',i,' ndata= ',nAMDRdata(i),&
  &' varno=',(xAMDRdata(i,j,1),j=1,nAMDRdata(i)) 
  enddo

  END SUBROUTINE PseudoAMDRProc 
