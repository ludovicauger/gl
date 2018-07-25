      MODULE mod_domain
!
      use glkind, only : jpim,jprb
      use mod_kons, only : missing

      use typez, only : geometry
      use spectral, only : do_spectral, nspec

      implicit none

#ifdef NETHERLANDS 
!
! test with Dutch radar data (DOMAIN NETHERLANDS 800x800) 
!
      integer(kind=jpim),         parameter :: nsmax=399, nmsmax=399
      integer(kind=jpim),         parameter :: nxmod=789, nymod=789, nlevmod=65
      integer(kind=jpim),         parameter :: nxmodez=800, nymodez=800
#endif
#ifdef IBERIA

!  AROME IBERIA_2.5 (1,565) x (1,469) EXZ excluded (v37)
!  x -> 565+11=576
!  y -> 469+11=480
!
! Ellip. trunc nsmax=(nlat-2)/2=239 , nmsmax=(nlon-2)/2=287

      integer(kind=jpim),         parameter :: nsmax=239, nmsmax=287
      integer(kind=jpim),         parameter :: nxmod=565, nymod=469, nlevmod=65
      integer(kind=jpim),         parameter :: nxmodez=576, nymodez=480
#endif

#ifdef IBERIAxxm

!  AROME IBERIAxxm_2.5 (1,789) x (1,637) EXZ excluded (v38) 
!  x -> 789+11=800
!  y -> 637+11=648
!
! Ellip. trunc nsmax=(nlate-2)/2=323 , nmsmax=(nlone-2)/2=399

      integer,         parameter :: nsmax=323, nmsmax=399
      integer,         parameter :: nxmod=789, nymod=637, nlevmod=65
      integer,         parameter :: nxmodez=800, nymodez=648
#endif

#ifdef IBERIAxl

!  AROME IBERIAxl_2.5 (1,1141) x (1,853) EXZ excluded (v40)
!  x -> 1141+11=1152 
!  y -> 853+11=864
!
! Ellip. trunc nsmax=(nlate-2)/2=431 , nmsmax=(nlone-2)/2=575 
!
      integer,         parameter :: nsmax=431, nmsmax=575
      integer,         parameter :: nxmod=1141, nymod=853, nlevmod=65
      integer,         parameter :: nxmodez=1152, nymodez=864
#endif

      real(kind=jprb), allocatable :: afull(:),bfull(:),ahalf(:),bhalf(:)

! - 1  pressure
! - 6  oro
! - 11 T
! - 51 Q
! - 33 U
! - 34 V
! - 212 PD
! - 213 VD
! - 58 cloud ice
! - 62 precipitating rain
! - 76 cloud liquid water
! - 79 precipitating snow
! - 201 precipitating graupel
!
! from file
!
      real(kind=jprb), allocatable :: GMVPPS(:,:),GMVPORO(:,:)
      real(kind=jprb), allocatable :: GMVPUF5(:,:,:),GMVPVF5(:,:,:),GMVPVDF5(:,:,:),GMVPVVF5(:,:,:),GMVPPDF5(:,:,:)
      real(kind=jprb), allocatable :: GMVPTF5(:,:,:),GMVPRESF5(:,:,:) 
      real(kind=jprb), allocatable :: GMVPQF5(:,:,:),GMVPCLWF5(:,:,:),GMVPCIWF5(:,:,:),GMVPRWF5(:,:,:),GMVPSWF5(:,:,:),GMVPGWF5(:,:,:)

      real(kind=jprb), allocatable :: GMVPPSo(:,:)
      real(kind=jprb), allocatable :: GMVPUF5o(:,:,:),GMVPVF5o(:,:,:),GMVPVDF5o(:,:,:),GMVPVVF5o(:,:,:),GMVPPDF5o(:,:,:)
      real(kind=jprb), allocatable :: GMVPTF5o(:,:,:),GMVPRESF5o(:,:,:)  

      type(geometry) :: mgeom

      REAL(KIND=JPRB), ALLOCATABLE :: PRESH(:), PRESF(:), GEOPH(:), GEOPF(:)
      REAL(KIND=JPRB), ALLOCATABLE :: PCP(:), PR(:), PKAP(:)
      REAL(KIND=JPRB), ALLOCATABLE :: VDELB(:),VC(:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZDELP(:),ZRDELP(:),ZLNPR(:),ZALPH(:),ZRTGR(:),ZRPRE(:),ZRPP(:)
      REAL(KIND=JPRB), ALLOCATABLE :: MLAYER(:),SUMW(:),VVH(:), VVF(:)

      real(kind=jprb) :: fctime(5)

! GMVSPectral fields
      REAL(KIND=JPRB), ALLOCATABLE :: GMVSPU(:,:), GMVSPV(:,:), PSUB(:), PSVB(:), GMVSPVOR(:,:), GMVSPDIV(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: GMVSPT(:,:), GMVSPVD(:,:), GMVSPVD2(:,:), PSUBana(:), PSVBana(:), PSUBo(:), PSVBo(:) 

      REAL(KIND=JPRB), ALLOCATABLE :: GMVSPPD(:,:), GMVSPPD2(:,:), GMVSPPS(:)

      REAL(KIND=JPRB), ALLOCATABLE :: GMVSP_W(:,:), GMVSP_FI(:,:), GMVSP_SHD(:,:), GMVSP_GWRHS(:,:)

      INTEGER(KIND=JPIM) :: NPROMA
      REAL(KIND=JPRB), ALLOCATABLE :: ZGPUV(:,:,:)

      REAL(KIND=JPRB) :: ragob, ragin

      REAL(KIND=JPRB), ALLOCATABLE :: ZFCOVD(:,:,:), ZFCOVP(:,:,:), ZFCOVQ(:,:,:), ZFCOVTPS(:,:,:)
 
      CONTAINS

      subroutine InitializeGlobalFields(lh)

      implicit none

      logical, intent(in) :: lh

      integer(kind=jpim) :: istat

      if ( allocated(GMVPTF5) .or. allocated(GMVPQF5) .or. & 
     &     allocated(GMVPUF5) .or. allocated(GMVPVF5) .or. &
     &     allocated(GMVPVDF5) .or. allocated(GMVPPDF5) .or. allocated(GMVPVVF5) .or. &
     &     allocated(GMVPORO) .or. allocated(GMVPPS) ) then 
       print*,'initialize_globalfields: Fields already allocated'
       call abort
      endif

      if ( allocated(GMVPTF5o) .or.  allocated(GMVPPSo) .or. &
     &     allocated(GMVPUF5o) .or. allocated(GMVPVF5o) .or. &
     &     allocated(GMVPVDF5o) .or. allocated(GMVPPDF5o) .or. allocated(GMVPVVF5o) ) then
       print*,'initialize_globalfields: Fields already allocated'
       call abort
      endif

      allocate( GMVPTF5(nxmodez,nymodez,nlevmod), GMVPQF5(nxmodez,nymodez,nlevmod), &
     &          GMVPUF5(nxmodez,nymodez,nlevmod), GMVPVF5(nxmodez,nymodez,nlevmod), &
     &          GMVPVDF5(nxmodez,nymodez,nlevmod), GMVPVVF5(nxmodez,nymodez,nlevmod), &
     &          GMVPPDF5(nxmodez,nymodez,nlevmod), &
     &          GMVPORO(nxmodez,nymodez), GMVPPS(nxmodez,nymodez), stat=istat )  

      if ( istat /= 0 ) then
       print*,'InitializeGlobalFields: Allocation Error'
       call abort
      endif

      allocate( GMVPTF5o(nxmodez,nymodez,nlevmod), &
     &          GMVPUF5o(nxmodez,nymodez,nlevmod), GMVPVF5o(nxmodez,nymodez,nlevmod), &
     &          GMVPVDF5o(nxmodez,nymodez,nlevmod), GMVPVVF5o(nxmodez,nymodez,nlevmod), &
     &          GMVPPDF5o(nxmodez,nymodez,nlevmod), &
     &          GMVPPSo(nxmodez,nymodez), stat=istat )

      GMVPUF5=missing
      GMVPVF5=missing
      GMVPTF5=missing
      GMVPVDF5=missing
      GMVPVVF5=missing
      GMVPPDF5=missing
      GMVPPS=missing

      GMVPQF5=missing
      GMVPORO=missing

      GMVPUF5o=missing
      GMVPVF5o=missing
      GMVPTF5o=missing
      GMVPVDF5o=missing
      GMVPVVF5o=missing
      GMVPPDF5o=missing
      GMVPPSo=missing

      if ( .not.lh ) return

      if ( allocated(GMVPCIWF5) .or. &
     &     allocated(GMVPCLWF5) .or. allocated(GMVPSWF5) .or. &
     &     allocated(GMVPRWF5) .or. allocated(GMVPGWF5) ) then
       print*,'InitializeGlobalFields: Hydro Fields already allocated'
       call abort
      endif

      allocate( GMVPCLWF5(nxmodez,nymodez,nlevmod), GMVPCIWF5(nxmodez,nymodez,nlevmod), &
     &          GMVPSWF5(nxmodez,nymodez,nlevmod), GMVPRWF5(nxmodez,nymodez,nlevmod), &
     &          GMVPGWF5(nxmodez,nymodez,nlevmod), stat=istat )

      if ( istat /= 0 ) then
       print*,'InitializeGlobalFields: Hydro Allocation Error'
       call abort
      endif

      GMVPCLWF5=missing
      GMVPCIWF5=missing
      GMVPRWF5=missing
      GMVPSWF5=missing
      GMVPGWF5=missing

      end subroutine InitializeGlobalFields 
!
!!
!
      subroutine InitializeGlobalSPFields

      implicit none

      integer(kind=jpim) :: istat

! do_spectral flag avoids from multiple setups -> after first setup = flase

      if ( do_spectral .or. nspec <= 0 ) then
      print*,'initialize_globalSPfields: do_spectral ',do_spectral,' nspec ',nspec
      call abort
      endif

      if ( allocated(GMVSPU)  .or. allocated(GMVSPV)  .or. allocated(GMVSPVOR)  .or. allocated(GMVSPDIV) .or. &
     &     allocated(PSUB) .or. allocated(PSVB) .or. allocated(ZGPUV) .or. allocated(GMVSP_W) .or. &
     &     allocated(GMVSP_FI) .or. allocated(GMVSP_SHD) .or. &
     &     allocated(GMVSPT)  .or. allocated(GMVSPVD) .or. allocated(GMVSPVD2) .or. &
     &     allocated(GMVSPPD) .or. allocated (GMVSPPS) ) then
       print*,'initialize_globalGMVSPfields: Fields already allocated'
       call abort
      endif

      nproma=nxmodez*nymodez

      allocate( GMVSPU(nlevmod,nspec), GMVSPV(nlevmod,nspec), GMVSPDIV(nlevmod,nspec), GMVSPVOR(nlevmod,nspec), &
     &          PSUBana(nlevmod), PSVBana(nlevmod), PSUBo(nlevmod), PSVBo(nlevmod), PSUB(nlevmod), PSVB(nlevmod), &
     &          ZGPUV(nproma,14*nlevmod,1), GMVSP_W(nlevmod,nspec), &
     &          GMVSP_FI(nlevmod,nspec), GMVSP_SHD(nlevmod,nspec), GMVSP_GWRHS(nlevmod,nspec), &
     &          GMVSPT(nlevmod,nspec), GMVSPVD(nlevmod,nspec), GMVSPVD2(nlevmod,nspec), &
     &          GMVSPPD(nlevmod,nspec), GMVSPPD2(nlevmod,nspec), GMVSPPS(nspec), stat=istat )

      if ( istat /= 0 ) then
       print*,'InitializeGlobalSPFields: Allocation Error'
       call abort
      endif

      GMVSPU=missing
      GMVSPV=missing

      GMVSPDIV=missing
      GMVSPVOR=missing
      GMVSPT=missing
      GMVSPVD=missing
      GMVSPVD2=missing
      GMVSPPD=missing
      GMVSPPD2=missing
      GMVSPPS=missing

      GMVSP_W=missing
      GMVSP_FI=missing
      GMVSP_SHD=missing
      GMVSP_GWRHS=missing
 
      PSUB=missing
      PSVB=missing
      PSUBana=missing
      PSVBana=missing
      PSUBo=missing
      PSVBo=missing

      ZGPUV=missing

      end subroutine InitializeGlobalSPFields
!
!!
!
      subroutine InitializeLevels 

      implicit none

      integer(kind=jpim) :: istat

      if ( allocated(afull) .or. allocated(bfull) .or. allocated(ahalf) .or. allocated(bhalf) ) then
       print*,'InitializeLevels: Levels already allocated'
       call abort
      endif

      allocate( ahalf(0:nlevmod),bhalf(0:nlevmod),afull(nlevmod),bfull(nlevmod), stat=istat )

      if ( istat /= 0 ) then
       print*,'InitializeLevels: Allocation Error'
       call abort
      endif

      ahalf=missing
      bhalf=missing
      afull=missing
      bfull=missing

      if ( allocated(PRESH) .or. allocated(PRESF) .or. allocated(GEOPH) .or. allocated(GEOPF) .or. &
           allocated(PCP) .or. allocated(PR) .or. allocated(PKAP) .or. allocated(VDELB) .or. &
           allocated(VC)  .or. allocated(ZDELP) .or. allocated(ZRDELP) .or. allocated(ZLNPR) .or. &
           allocated(ZALPH) .or. allocated(ZRTGR) .or. allocated(ZRPRE) .or. allocated(ZRPP) .or. &
            allocated(VVH) .or. allocated(VVF).or. allocated(MLAYER) .or. allocated(SUMW) ) then
       print*,'InitializeLevels: Fields already allocated'
       call abort
      endif

      allocate(PCP(nlevmod),PR(nlevmod),PKAP(nlevmod),VDELB(nlevmod),VC(nlevmod),&
               ZDELP(nlevmod),ZRDELP(nlevmod),ZLNPR(nlevmod),ZALPH(nlevmod),&
               ZRTGR(nlevmod),ZRPRE(nlevmod),ZRPP(nlevmod), &
               PRESH(0:nlevmod),PRESF(nlevmod),GEOPH(0:nlevmod),GEOPF(nlevmod), &
               VVH(0:nlevmod), VVF(nlevmod), MLAYER(nlevmod), SUMW(nlevmod), stat=istat )

      if ( istat /= 0 ) then
       print*,'InitializeLevels(V): Allocation Error'
       call abort
      endif

      PRESH=missing
      PRESF=missing
      GEOPH=missing
      GEOPF=missing
      PCP=missing
      PR=missing
      PKAP=missing
      VDELB=missing
      VC=missing
      ZDELP=missing
      ZRDELP=missing
      ZLNPR=missing
      ZALPH=missing
      ZRTGR=missing
      ZRPRE=missing
      ZRPP=missing
      VVH=missing
      VVF=missing
      MLAYER=missing
      SUMW=missing 
      end subroutine InitializeLevels 


      subroutine DefineFullLevels

      implicit none

      integer(kind=jpim) :: k

      if ( .not.allocated(ahalf) .or. any( ahalf(0:nlevmod) == missing ) ) then
       print*,'DefineFullLevels: levels not initialized'
       call abort
      endif

      do k=nlevmod,1,-1
      afull(k) = 0.5_jprb * SUM(ahalf(k-1:k))
      bfull(k) = 0.5_jprb * SUM(bhalf(k-1:k))
      enddo

!
! VC    : (NFLEVG)   ;  =VAH(J)*VBH(J-1)-VAH(J-1)*VBH(J)
! VDELB : (NFLEVG)   ;  =VBH(J)-VBH(J-1)
!
      do k=nlevmod,1,-1
      VC(k)=ahalf(k)*bhalf(k-1)-ahalf(k-1)*bhalf(k)
      VDELB(k)=bhalf(k)-bhalf(k-1)
      enddo

      end subroutine DefineFullLevels 

      END MODULE mod_domain
