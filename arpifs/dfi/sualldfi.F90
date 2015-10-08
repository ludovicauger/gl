SUBROUTINE SUALLDFI(YDGEOMETRY,KULOUT)

!**** *SUALLDFI*  - Initialize commons for the digital filter when used
!     Purpose.
!     --------
!           Allocate arrays used as accumulators by the digital filter
!           and to temporarily store the midpoint state

!**   Interface.
!     ----------
!        *CALL* *SUALLDFI

!        Explicit arguments :
!        --------------------
!        KULOUT:  logical unit used for output

!        Implicit arguments :  Common YOMJCDFI
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        P. Gauthier   *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 98-10-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    27-Nov-2008 Jc-DFI for long windows
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMJCDFI , ONLY : RACCSPA3, RACCSPA2, RACCSPA1, NSUBDFI, DFICHECK
USE YOMMP0   , ONLY : NPRINTLEV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILEN
LOGICAL :: LLALLOC,LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALLDFI',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NFD2D=>YRDIMF%NFD2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR)
!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1

IF(LLP) WRITE(KULOUT,9000)'SUALLDFI- Initialization of the DFI at level 2'&
 & ,'Memory allocation for the accumulators and the mid-point'  
9000 FORMAT(//,8X,A,/,17X,A)

!     1. Memory allocation

LLALLOC = ALLOCATED(RACCSPA3 )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2*NS3D
  IF(LLP) WRITE(KULOUT,*)'  SUALLDFI-  allocating RACCSPA3. Length = ',ILEN
  ALLOCATE(RACCSPA3(NFLSUR,NSPEC2,NS3D,NSUBDFI))
ENDIF

LLALLOC = ALLOCATED(RACCSPA2 )
IF(.NOT.LLALLOC) THEN
  ILEN = NSPEC2*NFD2D
  IF(LLP) WRITE(KULOUT,*)'  SUALLDFI-  allocating RACCSPA2. Length = ',ILEN
  ALLOCATE(RACCSPA2(NSPEC2,NFD2D,NSUBDFI))
ENDIF

LLALLOC = ALLOCATED(RACCSPA1 )
IF(.NOT.LLALLOC) THEN
  ILEN = 2*NFLEVL
  IF(LLP) WRITE(KULOUT,*)'  SUALLDFI-  allocating RACCSPA1. Length = ',ILEN
  ALLOCATE(RACCSPA1(NFLEVL,2))
ENDIF

IF (.NOT.ALLOCATED(DFICHECK)) ALLOCATE(DFICHECK(NSUBDFI))

!     2. Setting the accumulators back to zero

RACCSPA3(:,:,:,:)=0.0_JPRB
RACCSPA2(:,:,:)  =0.0_JPRB
RACCSPA1(:,:)    =0.0_JPRB
DFICHECK(:) = 0.0_JPRB

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALLDFI',1,ZHOOK_HANDLE)
END SUBROUTINE SUALLDFI
