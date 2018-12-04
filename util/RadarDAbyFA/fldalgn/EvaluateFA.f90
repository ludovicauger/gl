      SUBROUTINE EvaluateFA(ctype)

      use mod_kons, only : jprb, jpim, missing 
      use mod_luio, only : nout
      use mod_domain, only : nlevmod
      use mod_radar, only : imn, jmn, idim, jdim, kmn, kmx, kdim, &
                            MODDOWSCAN, MODREFSCAN, OBSDOWSCAN, OBSREFSCAN, MODDOWSCANinit, MODREFSCANinit, THREF, rdnam 

      use mod_flds, only : sigVR
      use mod_fldalgn, only : fldalgnvlev, FAcorrectionDOW, FAcorrectionREF
      use mod_radarobop, only : HRADAROBOP
      use mod_obs, only : sigmaVRo, sigmaVR, sigmaVRmin
      use mod_nml, only : nscans
      use mod_mpi, only : myproc
            
      implicit none

      character(len=3), intent(in) :: ctype

      integer  :: dffcnt, dffcntall
      integer, parameter :: dffcntmax = 10000
      real(kind=jprb) :: dffo(dffcntmax), dff(dffcntmax)
      real(kind=jprb) :: maxi,mini,mean,stdevVR
      logical   :: lverbose
      character(len=6) :: clabel

      integer :: i,j,nx,isc,k 
      real(kind=jprb) :: xo, x1
!
      select case (ctype)

      case ('WND')

      dffo=0.0_jprb
      dff=0.0_jprb 
      dffcnt=0
      
      do i=1,idim
      do j=1,jdim

       ONSCANS1 : do isc=1,nscans
       if ( OBSDOWSCAN(i,j,isc) == missing .or. MODDOWSCANinit(i,j,isc) == missing ) cycle

       if ( dffcnt < dffcntmax ) dffcnt=dffcnt+1
       dffo(dffcnt)=OBSDOWSCAN(i,j,isc)-MODDOWSCANinit(i,j,isc) 
       dff(dffcnt)=OBSDOWSCAN(i,j,isc)-MODDOWSCAN(i,j,isc)

       xo=abs(OBSDOWSCAN(i,j,isc)- MODDOWSCANinit(i,j,isc))
       x1=abs(OBSDOWSCAN(i,j,isc)-  MODDOWSCAN(i,j,isc))

! FAcorrection = [ 0, inf). Only Ok if < 1.0
       FAcorrectionDOW(i,j,isc)= x1/(xo + epsilon(xo)) 
       enddo ONSCANS1 

      enddo
      enddo

      lverbose=.FALSE.
      clabel(1:5)='INNV '
      call Fnorm(dffo(1:dffcnt),dffcnt,maxi,mini,mean,stdevVR,clabel,lverbose)
      sigmaVRo=max(stdevVR,sigmaVRmin) 
      call Fnorm(dff(1:dffcnt),dffcnt,maxi,mini,mean,stdevVR,clabel,lverbose)
      sigmaVR=max(stdevVR,sigmaVRmin)
      
      do k=kmn,kmx
      write(nout(myproc),'(A,I2.2,3(A,F10.6))') 'EvaluateFA: k=',k,' sigmaVRo=',sigmaVRo,' sigmaVR=',sigmaVR,&
      ' profile=',sigmaVR*( sigVR(k)/maxval(sigVR(kmn:kmx)))
      enddo

      case ('REF')

      do i=1,idim
      do j=1,jdim

       ONSCANS2 : do isc=1,nscans
       if ( OBSREFSCAN(i,j,isc) == missing .or. MODREFSCANinit(i,j,isc) == missing ) cycle
       if ( OBSREFSCAN(i,j,isc) == THREF(i,j,isc) .and. MODREFSCANinit(i,j,isc) ==  THREF(i,j,isc) ) cycle

       nx=nx+1
       xo=abs( 10.0*LOG10(OBSREFSCAN(i,j,isc)/MODREFSCANinit(i,j,isc)) )
       x1=abs( 10.0*LOG10(OBSREFSCAN(i,j,isc)/MODREFSCAN(i,j,isc))  )

! FAcorrection = [ 0, inf). Only Ok if < 1.0
       FAcorrectionREF(i,j,isc)= x1/(xo + epsilon(xo))
       enddo ONSCANS2

      enddo
      enddo

      end select

      END SUBROUTINE EvaluateFA 
