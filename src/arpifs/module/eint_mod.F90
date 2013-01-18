MODULE EINT_MOD

!--------------------------------------------------------------------------
! EINT - Externalisable part of horizonal interpolators and halo management
!        used in the semi-Lagrangian scheme
!--------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC SL_STRUCT, DEALLO_SL_STRUCT, &
       & YRSL, YRAD, YROB, YROA, YRFP, YRRI, YRRO, YRPI, YRPO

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

  ! LNEW_MASK_SL: use the new mask MASK_SL2A
  LOGICAL            :: LNEW_MASK_SL=.FALSE.

  ! MASKS for on-demand SL comms
  INTEGER(KIND=JPIM),POINTER :: MASK_SL1(:)     => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL2(:)     => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL2A(:)    => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL3(:)     => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL2T(:,:)  => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL2AT(:,:) => NULL()
  INTEGER(KIND=JPIM),POINTER :: MASK_SL3T(:,:)  => NULL()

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

END TYPE SL_STRUCT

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

 
! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE DEALLO_SL_STRUCT(YDSL)
TYPE(SL_STRUCT) :: YDSL
IF(ASSOCIATED(YDSL%NSLSTA)) DEALLOCATE(YDSL%NSLSTA)
IF(ASSOCIATED(YDSL%NSLONL)) DEALLOCATE(YDSL%NSLONL)
IF(ASSOCIATED(YDSL%NSLOFF)) DEALLOCATE(YDSL%NSLOFF)
IF(ASSOCIATED(YDSL%NSLEXT    )) DEALLOCATE(YDSL%NSLEXT)
IF(ASSOCIATED(YDSL%NSLSENDPOS)) DEALLOCATE(YDSL%NSLSENDPOS)
IF(ASSOCIATED(YDSL%NSLRECVPOS)) DEALLOCATE(YDSL%NSLRECVPOS)
IF(ASSOCIATED(YDSL%NSLSENDPTR)) DEALLOCATE(YDSL%NSLSENDPTR)
IF(ASSOCIATED(YDSL%NSLRECVPTR)) DEALLOCATE(YDSL%NSLRECVPTR)
IF(ASSOCIATED(YDSL%NSLCORE)) DEALLOCATE(YDSL%NSLCORE)
IF(ASSOCIATED(YDSL%LSLCORE)) DEALLOCATE(YDSL%LSLCORE)
IF(ASSOCIATED(YDSL%NSLCOMM)) DEALLOCATE(YDSL%NSLCOMM)
IF(ASSOCIATED(YDSL%LSLCOMM)) DEALLOCATE(YDSL%LSLCOMM)
IF(ASSOCIATED(YDSL%MASK_SL1)) DEALLOCATE(YDSL%MASK_SL1)
IF(ASSOCIATED(YDSL%MASK_SL2)) DEALLOCATE(YDSL%MASK_SL2)
IF(ASSOCIATED(YDSL%MASK_SL2A)) DEALLOCATE(YDSL%MASK_SL2A)
IF(ASSOCIATED(YDSL%MASK_SL3)) DEALLOCATE(YDSL%MASK_SL3)
IF(ASSOCIATED(YDSL%MASK_SL2T)) DEALLOCATE(YDSL%MASK_SL2T)
IF(ASSOCIATED(YDSL%MASK_SL2AT)) DEALLOCATE(YDSL%MASK_SL2AT)
IF(ASSOCIATED(YDSL%MASK_SL3T)) DEALLOCATE(YDSL%MASK_SL3T)
IF(ASSOCIATED(YDSL%NSLMAP)) DEALLOCATE(YDSL%NSLMAP)
END SUBROUTINE DEALLO_SL_STRUCT

END MODULE EINT_MOD
