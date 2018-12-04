      MODULE mod_flds
!
      use glkind, only : jpim,jprb
      use mod_kons, only : missing
      use mod_domain, only : nlevmod
      use mod_radar, only : idim, jdim
      use mod_mpi, only : mxnrproc

      implicit none

! max dimensions for alignment ( idim <= mxfldalgxdim ; kdim <= mxfldalgnlev ) 

      integer(kind=jpim), parameter :: mxfldalgxdim=120, mxfldalgnlev=30
!
! from file
!
      real(kind=jprb), allocatable :: PPS(:,:),PORO(:,:)
      real(kind=jprb), allocatable :: PTF5o(:,:,:),PQF5o(:,:,:),PUF5o(:,:,:),PVF5o(:,:,:)
      real(kind=jprb), allocatable :: PCLWF5o(:,:,:),PCIWF5o(:,:,:),PSWF5o(:,:,:),PRWF5o(:,:,:),PGWF5o(:,:,:)
      real(kind=jprb), allocatable :: PTF5(:,:,:),PQF5(:,:,:),PUF5(:,:,:),PVF5(:,:,:)
      real(kind=jprb), allocatable :: PCLWF5(:,:,:),PCIWF5(:,:,:),PSWF5(:,:,:),PRWF5(:,:,:),PGWF5(:,:,:)
!
! derived
!
      real(kind=jprb), allocatable :: PGEOPF5(:,:,:),PGEOPH5(:,:,:),PPRESF5(:,:,:), VR(:,:,:), REF(:,:,:), PRH(:,:,:), PRHo(:,:,:)
      real(kind=jprb), allocatable :: Cub1(:,:,:), Cub2(:,:,:)
      logical, parameter :: LECMWF=.TRUE.,LDWMORH=.TRUE.,LNEIGE=.FALSE.
      real(kind=jprb), parameter :: PRHMAX=1.2, PRHMIN=0.0

      real(kind=jprb) :: sigVR(nlevmod), sigT(nlevmod), sigQ(nlevmod), sigRH(nlevmod) 
!
! lat/lon 
!
      real(kind=jprb), allocatable :: LATGP(:,:), LONGP(:,:) 
!
! Horizontal levels
!

      integer, parameter :: nbinshl=100
      real(kind=jprb) :: HEIGHT_HL(nlevmod)

!
! Spectral part
!
      integer(kind=jpim) :: iptsparr(mxnrproc,3)
      real(kind=jprb), allocatable :: SPVOR(:,:), SPDIV(:,:), SPVD(:,:), SPVD2(:,:), SPT(:,:), SPPD(:,:), SPPS(:) 
      integer(kind=jpim), allocatable :: iwvnarr(:,:)

      real(kind=jprb), allocatable :: SP_W(:,:), SP_FI(:,:), SP_SHD(:,:), SP_GWRHS(:,:), SPPD2(:,:)

      CONTAINS

      subroutine InitializeModelFields(dimx,dimy,lh)

      implicit none

      integer(kind=jpim), intent(in) :: dimx,dimy
      logical, intent(in) :: lh

      integer(kind=jpim) :: istat

      if ( dimx /= idim .or. dimy /= jdim ) then
       write (*,*) 'initialize_modelfields: dimx /= idim .or. dimy /= jdim'
       call abort
      endif

      sigVR=missing
      sigT=missing
      sigQ=missing
      sigRH=missing
      HEIGHT_HL=missing

      if ( allocated(PTF5) .or. allocated(PQF5) .or. allocated(PGEOPF5) .or. allocated(PGEOPH5) &
       .or. allocated(PPRESF5) .or. allocated(PUF5) .or. allocated(PVF5) .or. allocated(PORO) .or.  allocated(PPS) &
       .or. allocated(LATGP) .or. allocated(LONGP) .or. allocated(VR) .or. allocated(Cub1) .or. allocated(Cub2) .or. &
       allocated(PTF5o) .or. allocated(PQF5o) .or. allocated(PUF5o) .or. allocated(PVF5o) ) then
       write (*,*) 'initialize_modelfields: arrays already allocated '
       call abort 
      endif

      allocate( PTF5(dimx,dimy,nlevmod), PQF5(dimx,dimy,nlevmod), PGEOPF5(dimx,dimy,nlevmod), PGEOPH5(dimx,dimy,0:nlevmod), &
                PTF5o(dimx,dimy,nlevmod), PQF5o(dimx,dimy,nlevmod), PUF5o(dimx,dimy,nlevmod), PVF5o(dimx,dimy,nlevmod), &
                PPRESF5(dimx,dimy,nlevmod), &
                PUF5(dimx,dimy,nlevmod), PVF5(dimx,dimy,nlevmod), &
                PORO(dimx,dimy), PPS(dimx,dimy), &
                LATGP(dimx,dimy), LONGP(dimx,dimy), VR(dimx,dimy,nlevmod), &
                Cub1(dimx,dimy,nlevmod), Cub2(dimx,dimy,nlevmod), &
                stat=istat )

      if ( istat /= 0 ) then
       write (*,*) 'InitializeModelFields: Allocation Error'
       call abort
      endif

      PTF5=missing
      PQF5=missing
      PGEOPF5=missing
      PGEOPH5=missing
      PPRESF5=missing
      PUF5=missing
      PVF5=missing
      PORO=missing
      PPS=missing
      LATGP=missing
      LONGP=missing
      VR=missing
      Cub1=missing
      Cub2=missing
      PTF5o=missing
      PQF5o=missing
      PUF5o=missing
      PVF5o=missing

      if (.not. lh) return 

        allocate( PCLWF5(dimx,dimy,nlevmod), PCIWF5(dimx,dimy,nlevmod), PRWF5(dimx,dimy,nlevmod), &
                  PSWF5(dimx,dimy,nlevmod) , PGWF5(dimx,dimy,nlevmod) , REF(dimx,dimy,nlevmod), &
                  PRH(dimx,dimy,nlevmod), &
                  PCLWF5o(dimx,dimy,nlevmod), PCIWF5o(dimx,dimy,nlevmod), PRWF5o(dimx,dimy,nlevmod), &
                  PSWF5o(dimx,dimy,nlevmod) , PGWF5o(dimx,dimy,nlevmod),  &
                  PRHo(dimx,dimy,nlevmod), stat=istat )

        if ( istat /= 0 ) then
        write (*,*) 'InitializeModelFields: HYDRO Allocation Error'
        call abort
        endif

      PCLWF5=missing
      PCIWF5=missing
      PSWF5=missing
      PGWF5=missing
      PRWF5=missing
      REF=missing
      PRH=missing
      PCLWF5o=missing
      PCIWF5o=missing
      PSWF5o=missing
      PGWF5o=missing
      PRWF5o=missing
      PRHo=missing

      end subroutine InitializeModelFields
!
!!
!
      subroutine InitializeModelSPFields(dimsp)

      implicit none

      integer(kind=jpim), intent(in) :: dimsp

      integer(kind=jpim) :: istat

      if ( allocated(SPVOR) .or. allocated(SPDIV) .or. allocated(SPVD) .or. allocated(SPVD2) &
       .or. allocated(SP_W)  .or. allocated(SP_FI)  .or. allocated(SP_SHD) &
       .or. allocated(SPT)  .or. allocated(SPPD)  .or. allocated(SPPS) .or. allocated(iwvnarr) ) then 
       write (*,*) 'initialize_modelSPfields: arrays already allocated '
       call abort
      endif

      allocate( SPVOR(nlevmod,dimsp), SPDIV(nlevmod,dimsp), SPVD(nlevmod,dimsp), SPVD2(nlevmod,dimsp), &
                SP_W(nlevmod,dimsp), SP_FI(nlevmod,dimsp), SP_SHD(nlevmod,dimsp), &
                SPT(nlevmod,dimsp), SPPD(nlevmod,dimsp), SPPD2(nlevmod,dimsp), &
                SPPS(dimsp), SP_GWRHS(nlevmod,dimsp), iwvnarr(dimsp,3), stat=istat  )

      if ( istat /= 0 ) then
       write (*,*) 'InitializeModelSPFields: Allocation Error'
       call abort
      endif

      SPVOR=missing
      SPDIV=missing
      SPVD=missing
      SPVD2=missing
      SPT=missing
      SPPD=missing
      SPPD2=missing
      SPPS=missing

      SP_W=missing
      SP_FI=missing
      SP_SHD=missing

      SP_GWRHS=missing

      iwvnarr=-1

      end subroutine InitializeModelSPFields
  
      END MODULE mod_flds
