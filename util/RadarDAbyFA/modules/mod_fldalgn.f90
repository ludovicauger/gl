      MODULE mod_fldalgn

      use mod_kons, only : jprb, missing
      use mod_radar, only : mxnscans, idim, jdim, kdim

      implicit none
!
!                 DOW                        REF
!
! edata(:,:,1) -> Umodel                   model (Z)
! edata(:,:,2) -> Vmodel                  -
! edata(:,:,3) -> Fx ( u )                  Fx (Z)
! edata(:,:,4) -> Fy ( u )                  Fy (Z)
! edata(:,:,5) -> Fx ( v )                    -
! edata(:,:,6) -> Fy ( v )                    -
! grad(:,:,1) -> grad(u)                    grad(Z)
! grad(:,:,2) -> grad(v)                      -
! qdata(:,:,1:2) -> qdata(u)                qdata(Z) 
! qdata(:,:,3:4) -> qdata(v)                  - 
!
      real(kind=jprb), allocatable :: edata(:,:,:), qdata(:,:,:) 
      real(kind=jprb), allocatable :: dobfg(:,:), gradx(:,:,:),  grady(:,:,:),  gradxy(:,:,:)

      real(kind=jprb)      :: qnorm(2), qqnorm
      integer            :: iedata(2,2), oedata(2,2)
! 8 for all
! 3 just for rh, T, q
      integer, parameter :: maxnfields2drag=8, nfields2drag=3
      character(len=8)   :: cfield2drag(maxnfields2drag)

      real(kind=jprb), allocatable :: ProxyBounds(:,:,:)
      real(kind=jprb), allocatable :: field2dragBounds(:,:,:)

      integer, parameter  :: maxniters=100
      logical, parameter  :: lsmooth_dobfg=.TRUE.

      integer :: fldalgnvlev

! fldalgnvlev=0 dumb
! fldalgnvlev=1 shy
! fldalgnvlev=2 talkative   

      real(kind=jprb) :: fincTOT(maxniters), fincScan(maxniters,mxnscans)

      real(kind=jprb), allocatable :: fincLevel(:,:,:)
      integer, allocatable :: maxiters(:), miniters(:)

      integer :: lenf
      real(kind=jprb), allocatable :: digfilt(:,:)

      real(kind=jprb), allocatable  :: FAcorrectionDOW(:,:,:),  FAcorrectionREF(:,:,:)      

      CONTAINS

      subroutine initialize_algnfields(dimx,dimy,ctype)

      implicit none

      integer, intent(in) :: dimx,dimy
      character(len=3), intent(in) :: ctype
      integer :: istat

      if ( dimx /= 2*idim .or. dimy /= 2*jdim ) then
      write (*,*) 'initialize_algnfields: dimx /= 2*idim .or. dimy /= 2*jdim'
      CALL abort 
      endif

      if ( dimx /= dimy ) then
      write (*,*) 'initialize_algnfields: dimx /= dimy'
      CALL abort 
      endif

      iedata(1,1)=3
      iedata(1,2)=4
      iedata(2,1)=5
      iedata(2,2)=6

      oedata(1,1)=1
      oedata(1,2)=2
      oedata(2,1)=3
      oedata(2,2)=4

      
      IF ( allocated(edata) .and. size(edata,1) == dimx .and. size(edata,2) == dimy ) THEN

      edata=missing
      qdata=missing

      dobfg=missing
      gradx=missing
      grady=missing
      gradxy=missing

      if ( ctype(1:3) == 'WND' ) FAcorrectionDOW=missing
      if ( ctype(1:3) == 'REF' ) FAcorrectionREF=missing
 
      ELSE

      if ( allocated(edata) ) deallocate(edata)
      if ( allocated(qdata) ) deallocate(qdata)
      if ( allocated(dobfg) ) deallocate(dobfg)
      if ( allocated(gradx) ) deallocate(gradx)
      if ( allocated(grady) ) deallocate(grady)
      if ( allocated(gradxy)) deallocate(gradxy)

      if ( allocated(FAcorrectionDOW) ) deallocate(FAcorrectionDOW)
      if ( allocated(FAcorrectionREF) ) deallocate(FAcorrectionREF)

      allocate( edata(dimx,dimy,6), qdata(dimx,dimy,4), &
      dobfg(dimx,dimy), gradx(dimx,dimy,2), grady(dimx,dimy,2), gradxy(dimx,dimy,2), &
      FAcorrectionDOW(idim,jdim,mxnscans), FAcorrectionREF(idim,jdim,mxnscans), stat=istat ) 

      if ( istat /= 0 ) then
       write (*,*) 'initialize_algnfields: Allocation Error(1)'
       CALL abort
      endif

      edata=missing
      qdata=missing

      dobfg=missing
      gradx=missing
      grady=missing
      gradxy=missing

      FAcorrectionDOW=missing
      FAcorrectionREF=missing

      ENDIF

      IF ( allocated(maxiters) .and. size(maxiters) == kdim ) THEN 

      maxiters=maxniters
      miniters=5

      ProxyBounds=missing
      field2dragBounds=missing
      fincLevel=missing

      ELSE

      if ( allocated(fincLevel)) deallocate(fincLevel)
      if ( allocated(miniters) ) deallocate(miniters)
      if ( allocated(maxiters) ) deallocate(maxiters)
      if ( allocated(ProxyBounds) ) deallocate(ProxyBounds)
      if ( allocated(field2dragBounds) ) deallocate(field2dragBounds)

      allocate ( maxiters(kdim), miniters(kdim), fincLevel(2,maxniters,kdim), &
     &  ProxyBounds(2,kdim,2), field2dragBounds(maxnfields2drag,kdim,2), stat=istat )

      if ( istat /= 0 ) then
       write (*,*) 'initialize_algnfields: Allocation Error(3)'
       CALL abort
      endif

      maxiters=maxniters
      miniters=5

      ProxyBounds=missing
      field2dragBounds=missing
      fincLevel=missing

      ENDIF

      end subroutine initialize_algnfields

      END MODULE mod_fldalgn
