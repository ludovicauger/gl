      SUBROUTINE RadarThinning(cmode)
      
      use mod_kons, only : jpim, jprb, missing, RG
      use mod_luio, only : nout
      use mod_domain, only : nlevmod
      use mod_radar, only : imn, imx, jmn, jmx, idim, jdim, kmn, kmx, kdim, rdnam
      use mod_flds, only :  PGEOPF5, HEIGHT_HL, PTF5, PQF5, PRH, PTF5o, PQF5o, PRHo, sigT, sigQ, sigRH 
      use mod_fldalgn, only : FAcorrectionDOW, FAcorrectionREF
      use mod_obs, only : lthinningWNDMask, lthinningREFMask, sigmaT, sigmaQ, sigmaRH, &
                                    sigmaTmin, sigmaQmin, sigmaRHmin, hthin, vthin, minfacorr 
      use mod_obs, only : InitializeThinningMasks
      use mod_radarobop, only : HRADAROBOP
      use mod_nml, only : lhydro, nscans
      use mod_mpi, only : myproc

      implicit none

      character(len=1), intent(in) :: cmode

      integer :: k, i, j, iisc, isc, kmax(1), kkmax(1)
      integer :: pos3(3)

      integer  :: dffcnt, dffcntall
      integer, parameter :: dffcntmax = 50000
      real(kind=jprb) :: dff(dffcntmax,3)
      real(kind=jprb) :: maxi,mini,mean,stdev,stdevT,stdevQ,stdevRH
      character(len=6) :: clabel='      '
      logical, allocatable :: lmask(:,:,:)

!!!!!!!!!!!!
!!
      write(nout(myproc),*) 'RadarThinning:Running for radar '//trim(adjustl(rdnam))//' LHYDRO=',lhydro
      write(nout(myproc),'(A,I2.2,A,I2.2,A,F3.1)' ) 'RadarThinning: hthin=',hthin,' vthin=',vthin,' minfacorr=',minfacorr 

      CALL InitializeThinningMasks(idim,jdim)

      allocate(lmask(1:idim,1:jdim,1:kdim))

      lmask=.FALSE.
      where ( FAcorrectionDOW(:,:,1:nscans) /= missing ) lmask(:,:,1:nscans)=.TRUE. 
      write(nout(myproc),*) 'RadarThinning: #FAcorrectionDOW /= missing =',count(lmask)

      THNNWND : do
      if ( count(lthinningWNDMask) >= (idim*jdim)/(hthin*hthin) ) exit THNNWND
      if ( count(lmask) == 0 ) exit THNNWND

! FAcorrection = [ 0, inf). Only Ok if < minfacorr
      pos3=minloc(FAcorrectionDOW(:,:,1:nscans),mask=lmask(:,:,1:nscans))
      if (  FAcorrectionDOW(pos3(1),pos3(2),pos3(3)) > minfacorr ) exit THNNWND

      lmask(pos3(1)-hthin/2+1:pos3(1)+hthin/2,pos3(2)-hthin/2+1:pos3(2)+hthin/2,1:nscans)=.FALSE. 
 
      lthinningWNDMask(pos3(1),pos3(2))=.TRUE.
      enddo THNNWND 

      write(nout(myproc),*) 'RadarThinning: count(lthinningWNDMask)=',count(lthinningWNDMask)
!
!!
!
      IF ( .not.lhydro ) return 

      lmask=.FALSE.
      where ( FAcorrectionREF(:,:,1:nscans) /= missing ) lmask(:,:,1:nscans)=.TRUE.
      write(nout(myproc),*) 'RadarThinning: #FAcorrectionREF /= missing =',count(lmask)

      THNNREF : do
      if ( count(lthinningREFMask) >= (idim*jdim)/(hthin*hthin) ) exit THNNREF
      if ( count(lmask) == 0 ) exit THNNREF

! FAcorrection = [ 0, inf). Only Ok if < minfacorr 
      pos3=minloc(FAcorrectionREF(:,:,1:nscans),mask=lmask(:,:,1:nscans))
      if  ( FAcorrectionREF(pos3(1),pos3(2),pos3(3)) > minfacorr ) exit THNNREF
   
      lmask(pos3(1)-hthin/2+1:pos3(1)+hthin/2,pos3(2)-hthin/2+1:pos3(2)+hthin/2,1:nscans)=.FALSE.

      lthinningREFMask(pos3(1),pos3(2))=.TRUE.
      enddo THNNREF 

      write(nout(myproc),*) 'RadarThinning:REF count(lthinningREFMask)=',count(lthinningREFMask)

      SELECT CASE (cmode)

      CASE ('A')

! Norms for position errors ( on model levels ) 

      sigmaT=0.0
      sigmaQ=0.0
      sigmaRH=0.0

      dffcnt=0
      do k=nlevmod,20,-1      
      do i=1,idim
      do j=1,idim
      if ( PGEOPF5(i,j,k)/RG > HEIGHT_HL(kmn) .or. PGEOPF5(i,j,k)/RG < HEIGHT_HL(kmx) ) cycle
      if ( any(FAcorrectionREF(i,j,1:nscans)== missing) .or. dffcnt > dffcntmax ) cycle
      dffcnt=dffcnt+1
      dff(dffcnt,1)=PTF5(i,j,k)-PTF5o(i,j,k)
      dff(dffcnt,2)=PQF5(i,j,k)-PQF5o(i,j,k)
      dff(dffcnt,3)=PRH(i,j,k) -PRHo(i,j,k)
      enddo
      enddo
      enddo

      call Fnorm(dff(1:dffcnt,1),dffcnt,maxi,mini,mean,stdevT,clabel(1:6),.FALSE.)
      sigmaT=max(stdevT,sigmaTmin)
      call Fnorm(dff(1:dffcnt,2),dffcnt,maxi,mini,mean,stdevQ,clabel(1:6),.FALSE.)
      sigmaQ=max(stdevQ,sigmaQmin) 
      call Fnorm(dff(1:dffcnt,3),dffcnt,maxi,mini,mean,stdevRH,clabel(1:6),.FALSE.)
      sigmaRH=max(stdevRH,sigmaRHmin) 

      do k=20,nlevmod
      write(nout(myproc),'(A,I2.2,3(A,F10.6,X,F10.6))') 'RadarThinning: k=',k,&
      ' sigmaT=',stdevT,sigmaT,' sigmaQ=',stdevQ,sigmaQ,' sigmaRH=',stdevRH,sigmaRH
      enddo

      CASE ('B')

! Thinning based on RH increments

      lthinningREFMask=.FALSE.

      lmask=.FALSE.
      do isc=1,nscans
      where ( HRADAROBOP(:,:,:,isc)> 1.E+12*epsilon(missing) ) lmask=.TRUE.
      enddo
      write(nout(myproc),*) 'RadarThinning:lmask =',count(lmask),' Hthreshold=',1.E+12*epsilon(missing)

      THNNREF2 : do
      if ( count(lthinningREFMask) >= (idim*jdim)/(hthin*hthin) ) exit THNNREF2
      if ( count(lmask) == 0 ) exit THNNREF2
      pos3=maxloc(abs(PRH(:,:,kmn:kmx)),mask=lmask)
      if (  abs(PRH(pos3(1),pos3(2),kmn+pos3(3)-1)) < sigmaRHmin ) exit THNNREF2 
      if (  all(FAcorrectionREF(pos3(1),pos3(2),1:nscans) == missing) ) then
      lmask(pos3(1),pos3(2),1:kdim)=.FALSE.
      else
      lmask(pos3(1)-hthin/2+1:pos3(1)+hthin/2,pos3(2)-hthin/2+1:pos3(2)+hthin/2,1:kdim)=.FALSE.
      lthinningREFMask(pos3(1),pos3(2))=.TRUE.
      endif
      enddo THNNREF2

      write(nout(myproc),*) 'RadarThinning:RH count(lthinningREFMask)=',count(lthinningREFMask),&
      ' RHthreshold ',sigmaRHmin

! Norms for position errors ( on horizontal levels )

      lmask=.FALSE.
      do isc=1,nscans
      where ( HRADAROBOP(:,:,:,isc)> 1.E+12*epsilon(missing) ) lmask=.TRUE.
      enddo

      dffcnt=0
      do i=1,idim
      do j=1,idim
      if ( .not.lthinningREFMask(i,j) ) cycle
      do k=kmn,kmx
      dffcnt=dffcnt+1
      if ( dffcnt > dffcntmax ) exit
      dff(dffcnt,1)=PTF5(i,j,k)
      dff(dffcnt,2)=PQF5(i,j,k)
      dff(dffcnt,3)=PRH(i,j,k)
      enddo
      enddo
      enddo

      write(nout(myproc),*) 'RadarThinning:RH dffcnt=',dffcnt

      stdevT=0.0
      stdevQ=0.0
      stdevRH=0.0

      if ( dffcnt > 0 ) then
      stdevT=sum(dff(1:dffcnt,1)*dff(1:dffcnt,1))
      stdevT=sqrt(stdevT/dffcnt)
      stdevQ=sum(dff(1:dffcnt,2)*dff(1:dffcnt,2))
      stdevQ=sqrt(stdevQ/dffcnt)
      stdevRH=sum(dff(1:dffcnt,3)*dff(1:dffcnt,3))
      stdevRH=sqrt(stdevRH/dffcnt)
      endif

      sigmaT=max(stdevT,sigmaTmin)
      sigmaQ=max(stdevQ,sigmaQmin)
      sigmaRH=max(stdevRH,sigmaRHmin)

      do k=kmn,kmx
      write(nout(myproc),'(A,I2.2,3(A,F10.6,X,F10.6,A,F10.6))') &
      'RadarThinning: k=',k,' sigmaT=',stdevT,sigmaT,' prof=',sigmaT*( sigT(k)/maxval(sigT(kmn:kmx))), &
      ' sigmaQ=',stdevQ,sigmaQ,' prof=',sigmaQ*( sigQ(k)/maxval(sigQ(kmn:kmx))),&
      ' sigmaRH=',stdevRH,sigmaRH,' prof=',sigmaRH*( sigRH(k)/maxval(sigRH(kmn:kmx)))
      enddo

      END SELECT 

      END SUBROUTINE RadarThinning 
