      MODULE mod_radar
!
      use glkind, only : jpim,jprb
      use mod_kons, only : missing
      use mod_nml, only : mxnradars, mxnscans

      implicit none

      integer(kind=jpim), parameter :: ncols=240, nrows=450

      real(kind=jprb)    :: radarelev(mxnscans),radarsensib,radaratte,radarbeamw,radarlat,radarlon,radaralt
      real(kind=jprb)    :: radslopZ(mxnscans), radoffsZ(mxnscans), radslopD(mxnscans), radoffsD(mxnscans), radartime(6)

! for X-cal in Z
! 1 - min
! 2 - max
! 3 - mean
! 4 - stdev
      real(kind=jprb)    :: obscal(4,mxnscans), modcal(4,mxnscans), simrefcal(4,mxnscans), simdowcal(4,mxnscans)
!
      integer(kind=jpim) :: wmoid, radaractive(mxnscans,2)
      character(len=15)  :: rdnam
      integer(kind=jpim) :: ic, jc, jmn, jmx, imn, imx, idim, jdim, kmn, kmx, kdim
      integer(kind=jpim) :: leftm, rightm, bottm, upm
      real(kind=jprb)    :: xic, yjc
!
!  wmoid
!  radarlat
!  radarlon
!  radaralt
!  radarbeamw
!  radslopZ (missing)
!  radoffsZ (missing)
!  radslopD (missing)
!  radoffsD (missing)
!  radarsensib      
!  radardate(6) 

      real(kind=jprb)    :: radstatable(mxnradars,16)
!
! (nx,ny,NSCANS) 

      real(kind=jprb), allocatable :: ALTBEAMSCAN(:,:,:), projVR(:,:,:)
      real(kind=jprb), allocatable :: OBSDOWSCAN(:,:,:), OBSREFSCAN(:,:,:), THREF(:,:,:)
      real(kind=jprb), allocatable :: MODDOWSCAN(:,:,:), MODREFSCAN(:,:,:)
      real(kind=jprb), allocatable :: MODDOWSCANinit(:,:,:), MODREFSCANinit(:,:,:) 

      logical, allocatable :: ldiskmask(:,:,:)

! (nx,ny)
      real(kind=jprb), allocatable :: cosazim(:,:), sinazim(:,:)

! auxiliary 
      logical, allocatable :: lradarmask(:,:)

! for bogus radar data
      real(kind=jprb) :: bmetadata(34)

      CONTAINS

      subroutine InitializeRadarVolume(dimx,dimy,ns)

      implicit none

      integer(kind=jpim), intent(in) :: dimx,dimy,ns
      integer(kind=jpim) :: istat

      if ( allocated(ALTBEAMSCAN) .or. allocated(OBSDOWSCAN) .or. &
     &     allocated(MODDOWSCAN) .or. allocated(OBSREFSCAN) .or. &
     &     allocated(MODREFSCAN) .or. allocated(THREF) .or. allocated(MODDOWSCANinit) .or. allocated(MODREFSCANinit) .or. &
     &     allocated(sinazim) .or. allocated(cosazim) .or. allocated(projVR) .or. &
     &     allocated(lradarmask) .or. allocated(ldiskmask) ) then
       write (*,*) 'initialize_radarscanvolume: Arrays already allocated'
       call abort
      endif

      allocate ( MODDOWSCAN(dimx,dimy,ns), OBSDOWSCAN(dimx,dimy,ns), &
     &           ALTBEAMSCAN(dimx,dimy,ns), OBSREFSCAN(dimx,dimy,ns), &
     &           MODREFSCAN(dimx,dimy,ns), THREF(dimx,dimy,ns), MODDOWSCANinit(dimx,dimy,ns), MODREFSCANinit(dimx,dimy,ns), &
     &           lradarmask(dimx,dimy), ldiskmask(dimx,dimy,ns), &
     &           sinazim(dimx,dimy), cosazim(dimx,dimy), projVR(dimx,dimy,ns), stat=istat ) 

      if ( istat /= 0 ) then
       write (*,*) 'InitializeRadarVolume: Allocation Error'
       stop 
      endif

      ALTBEAMSCAN=missing
      OBSDOWSCAN=missing
      MODDOWSCAN=missing
      OBSREFSCAN=missing
      MODREFSCAN=missing
      THREF=missing
      MODDOWSCANinit=missing
      MODREFSCANinit=missing
      sinazim=missing
      cosazim=missing
      projVR=missing
      obscal=missing
      modcal=missing
      simrefcal=missing
      simdowcal=missing

      lradarmask=.FALSE.
      ldiskmask=.FALSE.

      end subroutine InitializeRadarVolume 
!
      subroutine InitializeBmetadata

      implicit none

! wmoblock
      bmetadata(1)=1
! wmostat
      bmetadata(2)=missing
! year
      bmetadata(3)=missing
! month
      bmetadata(4)=missing
! day
      bmetadata(5)=missing
! hour
      bmetadata(6)=missing
! min
      bmetadata(7)=missing
! sec
      bmetadata(8)=missing
! radar lat
      bmetadata(9)=missing
! radar lon
      bmetadata(10)=missing
! radar sta height
      bmetadata(11)=missing
! radar constant
      bmetadata(12)=71.62
! 3-dB beamwidth (degree)
      bmetadata(13)=0.9
! Antenna Height above tower base
      bmetadata(14)=0.0_jprb 
! freq
      bmetadata(15)=5600000000.0
! prf
      bmetadata(16)=1200.0
! pulse width
      bmetadata(17)=0.5
! Minimum detectable signal at 1 Km (sensibility) dBZo
      bmetadata(18)=-34.64 
! n pulses
      bmetadata(19)=64.0
! 2-way csk dBZ/km
      bmetadata(20)=0.016
! rbinsize
      bmetadata(21)=500.0
! az res
      bmetadata(22)=0.8
! bin offset
      bmetadata(23)=130.0
! az offset
      bmetadata(24)=0.0
! ncols
      bmetadata(25)=ncols 
! nrows
      bmetadata(26)=nrows
! elev
      bmetadata(27)=missing
! spind ( counter-clockwise)
      bmetadata(28)=2 
! dBZ offset
      bmetadata(29)=missing
! dBZ incr
      bmetadata(30)=missing
! DOW offset
      bmetadata(31)=missing
! DOW incr
      bmetadata(32)=missing
! W offset
      bmetadata(33)=0.0
! W incr
      bmetadata(34)=0.06

      end subroutine InitializeBmetadata

      END MODULE mod_radar
