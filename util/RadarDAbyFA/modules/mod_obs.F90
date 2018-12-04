      MODULE mod_obs
!
      use mod_kons, only :  jprb, jpim, missing
      use mod_nml, only : lupsclFA, mxnradars 
      use mod_mpi, only : mxnrproc

      implicit none
!
      character(len=64)  :: odb_dbname_ccma, odb_dbname_ecma
      integer(kind=jpim) :: odb_handle_ccma, odb_handle_ecma
      real(kind=jprb)    :: odb_mdi

! for pseudo-AMDR
      integer(kind=jpim), parameter :: mxAMDRobs=2500, mxAMDRdata=5
      integer(kind=jpim) :: nAMDRobs
      integer(kind=jpim), allocatable :: nAMDRdata(:)
      real(kind=jprb), allocatable ::  xAMDRobs(:,:), xAMDRdata(:,:,:)

! for Radar
      integer(kind=jpim), parameter :: mxRADARobs=2500, mxRADARdata=9
      integer(kind=jpim)  :: nRADARobs
      integer(kind=jpim), allocatable :: nRADARdata(:)
      real(kind=jprb), allocatable  :: xRADARobs(:,:), xRADARdata(:,:,:)

! ODB tables, dimensions assuming at least 2*mxnrproc pools
! radar_obs/pool <= mxnrproc*mxRADARobs/(2*mxnrproc)

      integer(kind=jpim), parameter :: dimthdr=mxAMDRobs/2+1
      integer(kind=jpim), parameter :: dimtbod=dimthdr*mxRADARdata+1

! ECMA

#ifdef V38
      integer(kind=jpim), parameter :: ecma_nc_dsc=24
      integer(kind=jpim), parameter :: ecma_nc_tst=5
      integer(kind=jpim), parameter :: ecma_nc_hdr=88
      integer(kind=jpim), parameter :: ecma_nc_bod=29
      integer(kind=jpim), parameter :: ecma_nc_err=9

      integer(kind=jpim), parameter :: ecma_nc_sat=31
      integer(kind=jpim), parameter :: ecma_nc_rad=34
      integer(kind=jpim), parameter :: ecma_nc_rbd=15
      integer(kind=jpim), parameter :: ecma_nc_rst=8
#endif

#ifdef V40
      integer(kind=jpim), parameter :: ecma_nc_dsc=24
      integer(kind=jpim), parameter :: ecma_nc_tst=6
      integer(kind=jpim), parameter :: ecma_nc_hdr=67
      integer(kind=jpim), parameter :: ecma_nc_bod=33
      integer(kind=jpim), parameter :: ecma_nc_err=10

      integer(kind=jpim), parameter :: ecma_nc_sat=31
      integer(kind=jpim), parameter :: ecma_nc_rad=34
      integer(kind=jpim), parameter :: ecma_nc_rbd=15
      integer(kind=jpim), parameter :: ecma_nc_rst=8
#endif

      real(8) :: ecma_desc(2,0:ecma_nc_dsc), ecma_tslotindx(2,0:ecma_nc_tst)
      real(8) :: ecma_hdr(dimthdr,0:ecma_nc_hdr), ecma_sat(dimthdr,0:ecma_nc_sat),  ecma_radar(dimthdr,0:ecma_nc_rad)
      real(8) :: ecma_radarbody(dimtbod,0:ecma_nc_rbd), ecma_body(dimtbod,0:ecma_nc_bod),  ecma_errstat(dimtbod,0:ecma_nc_err)
      real(8) :: ecma_radarstation(mxnradars+1,0:ecma_nc_rst)

! CCMA

#ifdef V38
      integer(kind=jpim), parameter :: ccma_nc_dsc=24
      integer(kind=jpim), parameter :: ccma_nc_tst=5
      integer(kind=jpim), parameter :: ccma_nc_indx=8
      integer(kind=jpim), parameter :: ccma_nc_hdr=88
      integer(kind=jpim), parameter :: ccma_nc_surf=11
      integer(kind=jpim), parameter :: ccma_nc_bod=33
      integer(kind=jpim), parameter :: ccma_nc_err=10
      integer(kind=jpim), parameter :: ccma_nc_upd=6

      integer(kind=jpim), parameter :: ccma_nc_con=8
      integer(kind=jpim), parameter :: ccma_nc_cbd=3

      integer(kind=jpim), parameter :: ccma_nc_sat=31
      integer(kind=jpim), parameter :: ccma_nc_rad=34
      integer(kind=jpim), parameter :: ccma_nc_rbd=15
      integer(kind=jpim), parameter :: ccma_nc_rst=8
#endif

#ifdef V40
      integer(kind=jpim), parameter :: ccma_nc_dsc=24
      integer(kind=jpim), parameter :: ccma_nc_tst=6
      integer(kind=jpim), parameter :: ccma_nc_indx=9
      integer(kind=jpim), parameter :: ccma_nc_hdr=67
      integer(kind=jpim), parameter :: ccma_nc_surf=11
      integer(kind=jpim), parameter :: ccma_nc_bod=33
      integer(kind=jpim), parameter :: ccma_nc_err=10
      integer(kind=jpim), parameter :: ccma_nc_upd=6

      integer(kind=jpim), parameter :: ccma_nc_con=9
      integer(kind=jpim), parameter :: ccma_nc_cbd=3

      integer(kind=jpim), parameter :: ccma_nc_sat=31
      integer(kind=jpim), parameter :: ccma_nc_rad=34
      integer(kind=jpim), parameter :: ccma_nc_rbd=15
      integer(kind=jpim), parameter :: ccma_nc_rst=8
#endif

      real(8) :: ccma_desc(2,0:ccma_nc_dsc), ccma_tslotindx(2,0:ccma_nc_tst)
      real(8) :: ccma_indx(dimthdr,0:ccma_nc_indx), ccma_hdr(dimthdr,0:ccma_nc_hdr)
      real(8) :: ccma_surf(dimthdr,0:ccma_nc_surf), ccma_conv(dimthdr,0:ccma_nc_con), ccma_sat(dimthdr,0:ccma_nc_sat)
      real(8) :: ccma_radar(dimthdr,0:ccma_nc_rad)
      real(8) :: ccma_convbdy(dimtbod,0:ccma_nc_cbd)
      real(8) :: ccma_radarbody(dimtbod,0:ccma_nc_rbd), ccma_body(dimtbod,0:ccma_nc_bod), ccma_errstat(dimtbod,0:ccma_nc_err)
      real(8) :: ccma_updt1(dimtbod,0:ccma_nc_upd), ccma_updt2(dimtbod,0:ccma_nc_upd), ccma_updt3(dimtbod,0:ccma_nc_upd)
      real(8) :: ccma_radarstation(mxnradars+1,0:ccma_nc_rst)

! for balancing among tasks
      integer(kind=jpim), parameter :: ntrans=mxnrproc
      integer(kind=jpim), dimension(2,2,ntrans) :: ptable_r, ptable_a
      integer(kind=jpim), dimension(2,ntrans)   :: ttable_r, ttable_a

! for passing over info to ODB filling routines
!      integer(kind=jpim), dimension(mxnrproc) ::  np_ccma_proc, np_ecma_proc, fp_ccma_proc, fp_ecma_proc

! PostProcessing 
      logical, allocatable :: lthinningWNDMask(:,:), lthinningREFMask(:,:)

      real(kind=jprb) :: sigmaVRo, sigmaVR, sigmaT, sigmaQ, sigmaRH
      real(kind=jprb), parameter :: sigmaVRmin=2.0, sigmaTmin=1.0, sigmaQmin=0.005, sigmaRHmin=0.05

      integer(kind=jpim), parameter :: hthin=8
      integer(kind=jpim), parameter :: vthin=4
      real(kind=jprb), parameter :: minfacorr=0.9

! For UpScl
! obs_error= (sigmaVRo,sigmaT,sigmaQ,sigmaRH)*wobs
! fg_error=  (sigmaVRo,sigmaT,sigmaQ,sigmaRH)*(1-wobs)
!
! For Amplt.
! obs_error= sigmaVR
! fg_error=  sigmaVR ( but not used)

      real(kind=jprb), parameter :: wobs=0.1
! 
      CONTAINS

      subroutine InitializeObsArrays

      implicit none

      integer(kind=jpim) :: istat

      if ( allocated(nRADARdata) .or. allocated(xRADARobs) .or. allocated(xRADARdata) .or. &
           allocated(nAMDRdata)  .or. allocated(xAMDRobs)  .or. allocated(xAMDRdata) ) then 
       write (*,*) 'InitializeObsArrays: Obs arrays already allocated'
       CALL abort
      endif

      istat=-1
      allocate ( nRADARdata(mxRADARobs), xRADARobs(mxRADARobs,10), xRADARdata(mxRADARobs,mxRADARdata,15), &
                 stat=istat) 

      if ( istat /= 0 ) then
       write (*,*) 'InitializeObsArrays: Allocation Error for RADAR obs'
       CALL abort
      endif

      nRADARobs=0
      nRADARdata=0
      xRADARobs=missing
      xRADARdata=missing
      
      if ( .not. lupsclFA ) return 

      istat=-1

      allocate ( nAMDRdata(mxAMDRobs), xAMDRobs(mxAMDRobs,7), xAMDRdata(mxAMDRobs,mxAMDRdata,7), &
                 stat=istat )  

      if ( istat /= 0 ) then
       write (*,*) 'InitializeObsArrays: Allocation Error for PseudoAMDR obs'
       CALL abort
      endif
 
      nAMDRobs=0
      nAMDRdata=0
      xAMDRobs=missing
      xAMDRdata=missing

      end subroutine InitializeObsArrays

      subroutine InitializeThinningMasks(dimx,dimy)

      implicit none

      integer(kind=jpim), intent(in) :: dimx, dimy
      integer(kind=jpim) :: istat

      if ( allocated(lthinningWNDMask) .or. allocated(lthinningREFMasK) ) then 
       write (*,*) 'InitializeThinningMasks: masks already allocated'
       CALL abort
      endif

      allocate( lthinningWNDMask(dimx,dimy), lthinningREFMask(dimx,dimy), stat=istat )

      if ( istat /= 0 ) then
       write (*,*) 'InitializeObsArrays: Allocation Error'
       CALL abort
      endif

      lthinningWNDMask=.FALSE.
      lthinningREFMask=.FALSE.

      end subroutine InitializeThinningMasks

      END MODULE mod_obs
