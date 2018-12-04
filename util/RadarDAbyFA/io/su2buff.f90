      SUBROUTINE su2buff(cmode)

      use mod_nml
      use mod_mpi 
      use mod_domain, only : mgeom, nlevmod, ahalf, bhalf, DefineFullLevels, InitializeLevels, fctime

      implicit none

      character(len=3), intent(in) :: cmode
      integer :: i,j 
      character(len=mxrdnamelength) :: caux
!
! executables

      if ( myproc /= 1 ) then
      print*,'Error, su2buff should be called from root'
      call abort
      endif

      IF ( cmode == 'FAL' .or. cmode == 'VER' .or. cmode == 'TST' ) THEN
 
      ibufsu(1)=vdate
      ibufsu(2)=vtime
      ibufsu(3)=npools
      ibufsu(4)=nradars
      ibufsu(5)=nscans
      ibufsu(6)=irtype
      ibufsu(7)=initNH
      ibufsu(8)=verboselev
     
      if ( cmode == 'TST' ) then
      ibufsu(9)=nmlrdobs
      ibufsu(10)=nmlamdrobs
      endif

      do i=1,nradars*nscans 
      ibufsu(mxnmlnintv+i)=nbins(i)
      enddo
      do i=1,nradars
      ibufsu(mxnmlnintv+nradars*nscans+i)=lun4radar(i)
      enddo

      if ( lnhBAL ) then
      lradarODB=.FALSE.
      lINConModLevels=.TRUE.
      lupsclFA=.FALSE.
      lhydro=.FALSE.
      endif

      lbufsu(1)=lradarODB
      lbufsu(2)=lINConModLevels
      lbufsu(3)=lupsclFA
      lbufsu(4)=lhydro
      lbufsu(5)=lnhBAL 
      lbufsu(7)=lDumpFAflds4GRADS
      lbufsu(8)=lDumpGFflds4GRADS
      lbufsu(9)=lvorfil
      lbufsu(10)=lVVscale

      do i=1,nradars
      do j=1,mxrdnamelength
      cbufsu((i-1)*mxrdnamelength+j)=radarnames(i)(j:j)
      enddo
      enddo

      ELSEIF ( cmode == 'POB' ) THEN

      ibufsu(1)=vdate
      ibufsu(2)=vtime
      ibufsu(8)=verboselev
      ibufsu(9) =k0pob
      ibufsu(10)=k1pob
      ibufsu(11)=i0pob
      ibufsu(12)=i1pob
      ibufsu(13)=j0pob
      ibufsu(14)=j1pob

      lbufsu(5)=lnhBAL
      lbufsu(7)=lDumpPOB4GRADS
      lbufsu(8)=lDumpGFflds4GRADS
      lbufsu(9)=lvorfil
      lbufsu(10)=lVVscale
      lbufsu(12)=lHD
      lbufsu(13)=lTT
      lbufsu(14)=lPS
      lbufsu(15)=lVV

      do i=1,mxnradars
      do j=1,mxrdnamelength
      cbufsu((i-1)*mxrdnamelength+j)='X'
      enddo
      enddo

      ELSEIF ( cmode == 'BOG' ) THEN

! in this mode it does not read any namelist (defautl values) 

      vdate=int(fctime(1)*10000+fctime(2)*100+fctime(3))
      vtime=int(fctime(4)*10000)
      nradars=nproc
      nscans=2
      irtype=0
      verboselev=1

      ibufsu(1)=vdate
      ibufsu(2)=vtime
      ibufsu(3)=npools
      ibufsu(4)=nradars
      ibufsu(5)=nscans
      ibufsu(6)=irtype
      ibufsu(7)=initNH
      ibufsu(8)=verboselev

      do i=1,nradars*nscans
      nbins(i)=240
      ibufsu(mxnmlnintv+i)=nbins(i)
      enddo
      do i=1,nradars
      lun4radar(i)=10+(i-1)*3
      ibufsu(mxnmlnintv+nradars*nscans+i)=lun4radar(i)
      enddo

      lhydro=.TRUE.
      lnhBAL=.FALSE.

      lbufsu(1)=lradarODB
      lbufsu(2)=lINConModLevels
      lbufsu(3)=lupsclFA
      lbufsu(4)=lhydro
      lbufsu(5)=lnhBAL
      lbufsu(7)=lDumpFAflds4GRADS
      lbufsu(8)=lDumpGFflds4GRADS
      lbufsu(9)=lvorfil
      lbufsu(10)=lVVscale

      caux=' '
      caux(1:2)='RD'
      do i=1,nradars
      write(caux(3:4),'(I2.2)') i
      do j=1,mxrdnamelength
      radarnames(i)(j:j)=caux(j:j)
      cbufsu((i-1)*mxrdnamelength+j)=radarnames(i)(j:j)
      enddo
      ibufsu(9+(i-1)*3)=loclist(1+(i-1)*2)
      ibufsu(10+(i-1)*3)=loclist(2+(i-1)*2)
      ibufsu(11+(i-1)*3)=altdlist(i)
      enddo

      ENDIF

! common to all modes

      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+1)=mgeom%nlon
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+2)=mgeom%nlat
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+3)=mgeom%nlev
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+4)=mgeom%projection
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+5)=mgeom%center
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+6)=mgeom%subcenter
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+7)=mgeom%process
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+8)=mgeom%truncx
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+9)=mgeom%truncy
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+10)=mgeom%cie
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+11)=mgeom%nlat_i
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+12)=mgeom%nlon_i
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+13)=mgeom%nlat_e
      ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+14)=mgeom%nlon_e

      lbufsu(mxnmlnlogv+1)=mgeom%do_geo

      cbufsu(15*mxnradars+1)=mgeom%arakawa

      rbufsu(1)=mgeom%west
      rbufsu(2)=mgeom%south
      rbufsu(3)=mgeom%east
      rbufsu(4)=mgeom%north
      rbufsu(5)=mgeom%dlon
      rbufsu(6)=mgeom%dlat
      rbufsu(7)=mgeom%polat
      rbufsu(8)=mgeom%polon
      rbufsu(9)=mgeom%lonc
      rbufsu(10)=mgeom%latc
      rbufsu(11)=mgeom%projlat
      rbufsu(12)=mgeom%projlat2
      rbufsu(13)=mgeom%projlon

! run year, month, day, hour, minute and fcll 
      rbufsu(14)=fctime(1)
      rbufsu(15)=fctime(2)
      rbufsu(16)=fctime(3)
      rbufsu(17)=fctime(4)
      rbufsu(18)=fctime(5)

! SI Balances 
      rbufsu(19)=sitref
      rbufsu(20)=sitrefe
      rbufsu(21)=sipref
      rbufsu(22)=sitstep
      rbufsu(23)=vcweight

      rbufsu(24)=pdfactor
      rbufsu(25)=ragobfct
!
      rbufsu(26:nlevmod+26)=ahalf(0:nlevmod)
      rbufsu(nlevmod+27:2*nlevmod+27)=bhalf(0:nlevmod)

      END SUBROUTINE su2buff


      SUBROUTINE buff2su(cmode)

      use mod_nml
      use mod_luio, only : nout
      use mod_mpi 
      use mod_domain, only : mgeom, nlevmod, ahalf, bhalf, DefineFullLevels, InitializeLevels, fctime

      implicit none

      character(len=3), intent(in) :: cmode
      integer :: i,j

! executables
       
      if ( myproc == 1 ) then
      print*,'Error, buff2su should not run for root'
      call abort
      endif

      vdate=ibufsu(1)
      vtime=ibufsu(2)
      npools=ibufsu(3)
      nradars=ibufsu(4)
      nscans=ibufsu(5)
      irtype=ibufsu(6)
      initNH=ibufsu(7)
      verboselev=ibufsu(8)

      if ( cmode == 'TST' ) then
      nmlrdobs=ibufsu(9)
      nmlamdrobs=ibufsu(10)
      endif

      do i=1,nradars*nscans
      nbins(i)=ibufsu(mxnmlnintv+i)
      enddo
      do i=1,nradars
      lun4radar(i)=ibufsu(mxnmlnintv+nradars*nscans+i)
      enddo

      lradarODB=lbufsu(1)
      lINConModLevels=lbufsu(2)
      lupsclFA=lbufsu(3)
      lhydro=lbufsu(4)
      lnhBAL=lbufsu(5)

      lDumpFAflds4GRADS=lbufsu(7)

      if ( cmode == 'POB' ) then

      lDumpFAflds4GRADS=.FALSE.
      lDumpPOB4GRADS=lbufsu(7)

      lHD=lbufsu(12)
      lTT=lbufsu(13)
      lPS=lbufsu(14)
      lVV=lbufsu(15)
      k0pob=ibufsu(9) 
      k1pob=ibufsu(10)
      i0pob=ibufsu(11)
      i1pob=ibufsu(12)
      j0pob=ibufsu(13)
      j1pob=ibufsu(14)
      endif

      lDumpGFflds4GRADS=lbufsu(8)
      lvorfil=lbufsu(9)
      lVVscale=lbufsu(10)

      do i=1,nradars
      do j=1,mxrdnamelength
      radarnames(i)(j:j)=cbufsu((i-1)*mxrdnamelength+j)
      enddo
      enddo

      if ( cmode == 'BOG' ) then
      do i=1,nradars
      loclist(1+(i-1)*2)=ibufsu(9+(i-1)*3)
      loclist(2+(i-1)*2)=ibufsu(10+(i-1)*3)
      altdlist(i)=ibufsu(11+(i-1)*3)
      enddo

      endif

      mgeom%nlon=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+1)
      mgeom%nlat=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+2)
      mgeom%nlev=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+3)
      mgeom%projection=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+4)
      mgeom%center=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+5)
      mgeom%subcenter=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+6)
      mgeom%process=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+7)
      mgeom%truncx=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+8)
      mgeom%truncy=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+9)
      mgeom%cie=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+10)
      mgeom%nlat_i=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+11)
      mgeom%nlon_i=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+12)
      mgeom%nlat_e=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+13)
      mgeom%nlon_e=ibufsu(mxnmlnintv+mxnscans*mxnradars+mxnradars+14)

      mgeom%do_geo=lbufsu(mxnmlnlogv+1)

      mgeom%arakawa=cbufsu(15*mxnradars+1)

      mgeom%west=rbufsu(1)
      mgeom%south=rbufsu(2)
      mgeom%east=rbufsu(3)
      mgeom%north=rbufsu(4)
      mgeom%dlon=rbufsu(5)
      mgeom%dlat=rbufsu(6)
      mgeom%polat=rbufsu(7)
      mgeom%polon=rbufsu(8)
      mgeom%lonc=rbufsu(9)
      mgeom%latc=rbufsu(10)
      mgeom%projlat=rbufsu(11)
      mgeom%projlat2=rbufsu(12)
      mgeom%projlon=rbufsu(13)

      fctime(1)=rbufsu(14)
      fctime(2)=rbufsu(15)
      fctime(3)=rbufsu(16)
      fctime(4)=rbufsu(17)
      fctime(5)=rbufsu(18)

      sitref=rbufsu(19)
      sitrefe=rbufsu(20)
      sipref=rbufsu(21)
      sitstep=rbufsu(22)
      vcweight=rbufsu(23)
      pdfactor=rbufsu(24)
      ragobfct=rbufsu(25)
!
      call InitializeLevels

      ahalf(0:nlevmod)=rbufsu(26:nlevmod+26)
      bhalf(0:nlevmod)=rbufsu(nlevmod+27:2*nlevmod+27)

      call DefineFullLevels

      END SUBROUTINE buff2su 
