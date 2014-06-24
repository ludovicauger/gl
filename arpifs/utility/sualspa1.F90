SUBROUTINE SUALSPA1(YDSP)

!**** *SUALSPA1 * - Routine to allocate space for arrays where
!                   the local number of spectral coefficents needs to be known

!     Purpose.
!     --------
!           Allocate space

!**   Interface.
!     ----------
!        *CALL* *SUALSPA1*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad (Jan 2010): remove useless variables.
!        K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!        J.Hague   (Aug 2013): YDSP added
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NPRINTLEV, LALLOPR, LRUBC
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLUN   , ONLY : NULOUT
USE YOMGRIB  , ONLY : NGRBLNSP, NGRBZ, NGRBSP2
USE YOMSP_PTRS,ONLY : MSPTR_OR, MSPTR_SP
!USE SPECTRAL_FIELDS_MOD, ONLY: SPECTRAL_FIELD, ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(spectral_field), INTENT(INOUT)  :: YDSP

INTEGER(KIND=JPIM) :: IU
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NS2D=>YRDIMF%NS2D, NFC2D=>YRDIMF%NFC2D, NFD2D=>YRDIMF%NFD2D, &
 & NSPEC2=>YRDIM%NSPEC2)
IF (LHOOK) CALL DR_HOOK('SUALSPA1',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

IF (.NOT.ASSOCIATED(YDSP%SP2D)) THEN
  ALLOCATE(YDSP%SP2D(NSPEC2,NS2D))
  IF(LLP)WRITE(IU,9) 'SPA2     ',SIZE(YDSP%SP2D),SHAPE(YDSP%SP2D)
  YDSP%SP2D(1:NSPEC2,1:NS2D)=0.0_JPRB
ENDIF

IF (.NOT.ALLOCATED(NGRBSP2)) ALLOCATE(NGRBSP2(NS2D))
IF(LLP)WRITE(IU,9) 'NGRBSP2',SIZE(NGRBSP2),SHAPE(NGRBSP2)

IF(NFD2D > 0) THEN
  YDSP%SP  => YDSP%SP2D(1:NSPEC2,1)
  MSPTR_SP = 1
  NGRBSP2(1)=NGRBLNSP
!  IF(LRUBC) THEN
!    YDSP%VELT1  => YDSP%SP2D(1:NSPEC2,2)
!    YDSP%VELT1(:)=0.0_JPRB
!  ELSE
!    YDSP%VELT1  => YDSP%SP2D(1:NSPEC2,1)
!  ENDIF
ENDIF
IF(NFC2D > 0) THEN
  YDSP%OROG   => YDSP%SP2D(1:NSPEC2,NFD2D+1)
  MSPTR_OR = NFD2D+1
  NGRBSP2(NFD2D+1)=NGRBZ
ENDIF

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUALSPA1',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUALSPA1
