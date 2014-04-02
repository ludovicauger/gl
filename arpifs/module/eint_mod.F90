MODULE EINT_MOD

!--------------------------------------------------------------------------
! EINT - Externalisable part of horizonal interpolators and halo management
!        used for example in the semi-Lagrangian scheme
!
!   Modifications.
!   --------------
!     M. Fisher   7-March-2012 Use DEALLOCATE_IF_ASSOCIATED
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!--------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN    ,ONLY : NULOUT

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC SL_STRUCT, DEALLO_SL_STRUCT, UNUSED_HALO_STATS, &
       & YRSL, YRAD, YROB, YROA, YRFP, YRRI, YRRO, YRPI, YRPO, &
       & YRVSLETA, RVSPTRI, RVSPC, RFVV, RIPI, RSLD, RSLDW, R3DTW, &
       & TVSLETA, DEALLO_TVSLETA, JPDUP

TYPE SL_STRUCT

  ! CVER: two letter code describing the SL_STRUCT version
  !             'SL': SL advection
  !             'FP': Fullpos
  !             'OB': Observation
  !             'OA': Observation (adjoint)
  !             'RI': Radiation input
  !             'RO': Radiation output
  !             'PI': Physics input
  !             'PO': Physics output
  CHARACTER(LEN=2) :: CVER='XX'

  ! NSLGROUP: flag to allow different coding
  INTEGER(KIND=JPIM) :: NSLGROUP=0

  ! NSLSTA: interpolation buffer start position of grid columns.
  INTEGER(KIND=JPIM),POINTER :: NSLSTA(:)     => NULL()

  ! NSLONL: interpolation buffer number of grid column on latitudes.
  INTEGER(KIND=JPIM),POINTER :: NSLONL(:)     => NULL()

  ! NSLOFF: interpolation buffer offset to start of each row in.
  INTEGER(KIND=JPIM),POINTER :: NSLOFF(:)     => NULL()

  ! NSLEXT: pointer that makes sure addressing of points in the east-west
  !         extension zone is correct. It also handles the half latitude 
  !         shift of extension latitudes at the poles.
  INTEGER(KIND=JPIM),POINTER :: NSLEXT(:,:)   => NULL()

  ! LSLWHOLELAT: records whether complete latitude is present
  LOGICAL,POINTER :: LCOMPLAT(:)   => NULL()

  ! NLATGLO: global latitude
  INTEGER(KIND=JPIM),POINTER :: NLATGLO(:)   => NULL()

  ! DIST1GP: distance in kilometres of one grid point
  REAL(KIND=JPRB),POINTER :: DIST1GP(:)   => NULL()

  ! NSLSENDPOS: the addresses within the interpolation buffer of point
  !             sent from this PE (computed only if NPROC>1).
  INTEGER(KIND=JPIM),POINTER :: NSLSENDPOS(:) => NULL()

  ! NSLRECVPOS: the addresses within the interpolation buffer of point
  !             received on this PE (computed only if NPROC>1).
  INTEGER(KIND=JPIM),POINTER :: NSLRECVPOS(:) => NULL()

  ! NSLSENDPTR: pointer to the first point for each of the PE's that has
  !             to receive interpolation halo-data from this.
  !             Used for addressing NSLSENDPOS(). 
  !             Computed only if NPROC > 1.
  INTEGER(KIND=JPIM),POINTER :: NSLSENDPTR(:) => NULL()

  ! NSLRECVPTR: pointer to the first point for each of the PE's that are
  !             sending interpolation halo-data to this PE.
  !             Used for addressing NSLRECVPOS(). 
  !             Computed only if NPROC > 1.
  INTEGER(KIND=JPIM),POINTER :: NSLRECVPTR(:) => NULL()


  ! NSLCOMM: list of the processors this processor has to communicate
  !          with (computed only if NPROC>1).
  INTEGER(KIND=JPIM),POINTER :: NSLCOMM(:)    => NULL()

  ! LSLCOMM: flag indicating whether this processor needs to communicate 
  !          with a specific processor
  LOGICAL           ,POINTER :: LSLCOMM(:,:)  => NULL()

  ! NASLB1: local inner dimension of interpolation buffer.
  INTEGER(KIND=JPIM) :: NASLB1=0

  ! NASLB1_TRUE: local inner dimension of interpolation buffer,
  !              without padding for reducing memory conflicts
  INTEGER(KIND=JPIM) :: NASLB1_TRUE=0

  ! NSLPAD: number of pad words initialised to a huge number at either
  !         of side of the sl halo, used to trap halo problems.
  INTEGER(KIND=JPIM) :: NSLPAD=0

  ! LSLT_ARRAYS_INIT : true if on-demand per timestep masks are allocated
  LOGICAL            :: LSLT_ARRAYS_INIT=.FALSE.

  ! LSLONDEM: on-demand SL communications switch
  LOGICAL            :: LSLONDEM=.FALSE.

  ! LSLONDEM_ACTIVE: on-demand SL communications active switch
  LOGICAL            :: LSLONDEM_ACTIVE=.FALSE.

  ! NSAFEHALO: minimum of unused halo grid points on a latitude (West or East)
  ! over all latitudes of the halo
  INTEGER(KIND=JPIM) :: NUNUSEDHALO = 999999

  ! DISTSAFEHALO: minimum distance in km of unused halo grid points on a latitude
  ! (West or East) over all latitudes of the halo
  REAL(KIND=JPRB) :: DISTUNUSEDHALO = 999999.0_JPRB

  ! MASKS for on-demand SL comms
  INTEGER(KIND=JPIM),POINTER :: MASK_SL1(:)     => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL2(:)     => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL2T(:,:)  => NULL()

  ! NSLPROCS: number of processors to communicate with.
  INTEGER(KIND=JPIM) :: NSLPROCS=0

  ! NSLRPT: dimension for NSLRECVPOS (the number of columns received
  !         from other PE's when computing the halo for interpolations).
  INTEGER(KIND=JPIM) :: NSLRPT=0

  ! NSLSPT: dimension for NSLSENDPOS (the number of columns sent
  !         to other PE's when computing the halo for interpolations).
  INTEGER(KIND=JPIM) :: NSLSPT=0

  ! NSLWIDEN,NSLWIDES,NSLWIDEE,NSLWIDEW: number of grid points required for halo
  !                                      (resp. north, south, east, west).
  INTEGER(KIND=JPIM) :: NSLWIDEN=0
  INTEGER(KIND=JPIM) :: NSLWIDES=0
  INTEGER(KIND=JPIM) :: NSLWIDEE=0
  INTEGER(KIND=JPIM) :: NSLWIDEW=0

  ! NSLWIDE number of grid points required for halo
  INTEGER(KIND=JPIM) :: NSLWIDE=0

  ! NMAP: temporary data structure only for SL adjoint reproducibility
  INTEGER(KIND=JPIM),POINTER :: NSLMAP(:,:)       => NULL()

  ! NSLCORE: pointer to this processors core region points within the
  !          interpolation buffer.
  INTEGER(KIND=JPIM),POINTER :: NSLCORE(:)    => NULL()

  ! LSLCORE: T if NSLCORE point, F if not
  LOGICAL,POINTER            :: LSLCORE(:)    => NULL()

  ! MASK_SLTOT: sum of sl buffer points used in trajectory calc.
  !             used to optimise ngptotad and thereby improve performance
  INTEGER(KIND=JPIM),POINTER :: MASK_SLTOT(:) => NULL()

  ! Copy of some variables to simplify the call tree for the SL interface
  INTEGER(KIND=JPIM) :: NDGLG=0
  INTEGER(KIND=JPIM) :: NDLON=0
  INTEGER(KIND=JPIM) :: NDGSAG=0
  INTEGER(KIND=JPIM) :: NDGENG=0
  INTEGER(KIND=JPIM) :: NDGSAL=0
  INTEGER(KIND=JPIM) :: NDGENL=0
  INTEGER(KIND=JPIM) :: NDGSAH=0
  INTEGER(KIND=JPIM) :: NDGENH=0
  INTEGER(KIND=JPIM) :: NGPTOT=0
  INTEGER(KIND=JPIM) :: NDGUXL=0
  INTEGER(KIND=JPIM) :: NDLUNG=0
  INTEGER(KIND=JPIM) :: NDLUXG=0
  INTEGER(KIND=JPIM) :: NDGUNG=0
  INTEGER(KIND=JPIM) :: NDGUXG=0
  INTEGER(KIND=JPIM) :: NDSUR1=0
  INTEGER(KIND=JPIM) :: NDLSUR=0
  INTEGER(KIND=JPIM) :: NDGSUR=0
  INTEGER(KIND=JPIM) :: NPTRFLOFF=0
  INTEGER(KIND=JPIM) :: NFRSTLOFF=0
  INTEGER(KIND=JPIM) :: MYFRSTACTLAT=0
  INTEGER(KIND=JPIM) :: MYLSTACTLAT=0
  INTEGER(KIND=JPIM),POINTER :: NLOENG(:) => NULL()

END TYPE SL_STRUCT


!*    * Vertical geometry-dependent intermediate quantities used to
!       compute vertical weights in the interpolator.
TYPE TVSLETA
  !   VCUICO: is used to compute denominators of weights
  !           for vertical interpolations
  !           applied to full-level variables.
  REAL(KIND=JPRB),POINTER :: VCUICO(:,:)   => NULL()
  !   VCUICOH:is used to compute denominators of weights 
  !           for vertical interpolations
  !           applied to half-level variables.
  REAL(KIND=JPRB),POINTER :: VCUICOH(:,:)  => NULL()
  !   VSLD  : auxiliary quantity for SLHD interpolation weights on full levels
  REAL(KIND=JPRB),POINTER :: VSLD(:,:)     => NULL()
  !   VSLDH : auxiliary quantity for SLHD interpolation weights on half levels
  REAL(KIND=JPRB),POINTER :: VSLDH(:,:)    => NULL()
  !   VSLDW : weights for SLHD vertical Laplacian smoother on full levels
  REAL(KIND=JPRB),POINTER :: VSLDW(:,:,:)  => NULL()
  !   VSLDWH: weights for SLHD vertical Laplacian smoother on half levels
  REAL(KIND=JPRB),POINTER :: VSLDWH(:,:,:) => NULL()
  !   VRDETAR: ratio (eta(lbar)-eta(lbar-1))/(eta(lbar-1)-eta(lbar-2)),
  !            is used in the interpolation routine LAITVSPCQM to
  !            ensure monotonicity and conservation properties.
  REAL(KIND=JPRB),POINTER :: VRDETAR(:)    => NULL()
  !   NRLEVX: used to dimension NVAUTF and NVAUTH.
  INTEGER(KIND=JPIM)      :: NRLEVX = 1
  !   VRLEVX: REAL(NRLEVX)
  REAL(KIND=JPRB)         :: VRLEVX = 1.0_JPRB
  !   NVAUTF: NVAUTF(VRLEVX*eta) is the number of the layer (full level)
  !           immediately above "eta", and is bounded by 1 and nflevg-1.
  INTEGER(KIND=JPIM),POINTER :: NVAUTF(:)  => NULL()
  !   NVAUTH: NVAUTH(VRLEVX*eta) is the number of the interlayer (half level)
  !           immediately above "eta", and is bounded by 0 and nflevg-1.
  INTEGER(KIND=JPIM),POINTER :: NVAUTH(:)  => NULL()
END TYPE TVSLETA


! structures used to compute and fill halo for interpolations
! YRSL : semi-lagrangian advection
TYPE(SL_STRUCT),TARGET :: YRSL
! YRAD : semi-lagrangian advection (adjoint)
TYPE(SL_STRUCT),TARGET :: YRAD
! YRRI : model grid to radiation grid
TYPE(SL_STRUCT),TARGET :: YRRI
! YRRO : radiation grid to model grid
TYPE(SL_STRUCT),TARGET :: YRRO
! YRPI : dynamics grid to physics grid
TYPE(SL_STRUCT),TARGET :: YRPI
! YRPO : physics grid to dynamics grid
TYPE(SL_STRUCT),TARGET :: YRPO
! YRFP : required for fullpos
TYPE(SL_STRUCT),TARGET :: YRFP
! YROB : for observations
TYPE(SL_STRUCT),TARGET :: YROB
! YROB : for observations (adjoint)
TYPE(SL_STRUCT),TARGET :: YROA

TYPE(TVSLETA)          :: YRVSLETA

! -----------------------------------------------------------------------------

! * Variables related to use of spline cubic vertical interpolations.
! RVSPTRI,RVSPC      : are used to re-profile the field to be interpolated
!                      in routine VSPLTRANS.
! RFVV: is used in the computation of the vertical weights.
REAL(KIND=JPRB),ALLOCATABLE :: RVSPTRI(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RVSPC(:)
REAL(KIND=JPRB),ALLOCATABLE :: RFVV(:,:,:)

! * Horizontal geometry-dependent intermediate quantities used to
!   compute horizontal weights in the interpolator.
! RIPI        : bi-cubic interpolation coefficients: RIPI(.,j)=RIPI[j-1](.)
! RSLD        : auxiliary quantity for SLHD interpolation weights: RSLD(.,j)=RSLD[j](.)
! RSLDW       : weights for SLHD  Laplacian smoother in latitude
! R3DTW       : weights for 3D turb. Laplacian smoother in latitude

REAL(KIND=JPRB),ALLOCATABLE:: RIPI(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RSLD(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RSLDW(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: R3DTW(:,:,:)

! * Duplication of some dummy or local arrays for optimisation on NEC platform.
#ifdef NECSX
INTEGER(KIND=JPIM), PARAMETER :: JPDUP=33
#else
INTEGER(KIND=JPIM), PARAMETER :: JPDUP=1
#endif
 
! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------


SUBROUTINE DEALLO_SL_STRUCT(YDSL)
  USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  TYPE(SL_STRUCT), INTENT(INOUT) :: YDSL
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EINT_MOD:DEALLO_SL_STRUCT',0,ZHOOK_HANDLE)
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLSTA    )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLONL    )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLOFF    )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLEXT    )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%LCOMPLAT  )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NLATGLO   )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%DIST1GP   )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLSENDPOS)
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLRECVPOS)
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLSENDPTR)
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLRECVPTR)
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLCORE   )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%LSLCORE   )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLCOMM   )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%LSLCOMM   )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%MASK_SL1  )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%MASK_SL2  )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%MASK_SL2T )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NSLMAP    )
  CALL DEALLOCATE_IF_ASSOCIATED(YDSL%NLOENG    )
  IF (LHOOK) CALL DR_HOOK('EINT_MOD:DEALLO_SL_STRUCT',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_SL_STRUCT

! ------------------------------------------------------------------

SUBROUTINE UNUSED_HALO_STATS
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EINT_MOD:UNUSED_HALO_STATS',0,ZHOOK_HANDLE)
WRITE(NULOUT,'("MINIMUM UNUSED HALO GRID POINTS AND MINIMUM UNUSED HALO DISTANCE ",&
  &"PER LATITUDE OVER ALL HALO LATITUDES")')
CALL UNUSED_HALO_STATS1(YRSL)
CALL UNUSED_HALO_STATS1(YRAD)
CALL UNUSED_HALO_STATS1(YRRI)
CALL UNUSED_HALO_STATS1(YRRO)
CALL UNUSED_HALO_STATS1(YRPO)
CALL UNUSED_HALO_STATS1(YRPI)
CALL UNUSED_HALO_STATS1(YRFP)
CALL UNUSED_HALO_STATS1(YROB)
CALL UNUSED_HALO_STATS1(YROA)
IF (LHOOK) CALL DR_HOOK('EINT_MOD:UNUSED_HALO_STATS',1,ZHOOK_HANDLE)
END SUBROUTINE UNUSED_HALO_STATS

! ------------------------------------------------------------------

SUBROUTINE UNUSED_HALO_STATS1(YDSL)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(SL_STRUCT), INTENT(IN) :: YDSL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EINT_MOD:UNUSED_HALO_STATS1',0,ZHOOK_HANDLE)
IF( YDSL%NUNUSEDHALO /= 999999 )THEN
  WRITE(NULOUT,'("EINT_MOD: ",A," GRID POINTS=",I3," DISTANCE IN KM=",F8.1)')&
   & YDSL%CVER,YDSL%NUNUSEDHALO,YDSL%DISTUNUSEDHALO
ENDIF
IF (LHOOK) CALL DR_HOOK('EINT_MOD:UNUSED_HALO_STATS1',1,ZHOOK_HANDLE)
END SUBROUTINE UNUSED_HALO_STATS1

! ------------------------------------------------------------------

SUBROUTINE DEALLO_TVSLETA(YDVSLETA)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TVSLETA), INTENT(INOUT) :: YDVSLETA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EINT_MOD:DEALLO_TVSLETA',0,ZHOOK_HANDLE)
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%VCUICO)
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%VCUICOH)
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%VSLD   )
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%VSLDH  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%VSLDW  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%VSLDWH )
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%NVAUTF )
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%NVAUTH )
CALL DEALLOCATE_IF_ASSOCIATED(YDVSLETA%VRDETAR)
IF (LHOOK) CALL DR_HOOK('EINT_MOD:DEALLO_TVSLETA',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TVSLETA

! ------------------------------------------------------------------

END MODULE EINT_MOD
