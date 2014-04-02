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
USE YOMDIMF  , ONLY : NFD2D, NFC2D, NS2D    
USE YOMSP    , ONLY : SPA2, SPD2D, SPSP, SPC2D, SPOR, SPEVELT1  
USE YOMLUN   , ONLY : NULOUT
USE YOMGRIB  , ONLY : NGRBLNSP, NGRBZ, NGRBSP2
USE YOMSP_PTRS,ONLY : MSPTR_OR, MSPTR_SP

USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(spectral_field), OPTIONAL, INTENT(INOUT)  :: YDSP

INTEGER(KIND=JPIM) :: IU

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2)
IF (LHOOK) CALL DR_HOOK('SUALSPA1',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

! write(0,*) "JJJ SUALSPA1: NSPEC2,NS2D,NFD2D,NFC2D=",NSPEC2,NS2D,NFD2D,NFC2D

IF(.NOT.PRESENT(YDSP)) THEN
  ALLOCATE(SPA2(NSPEC2,NS2D))
  IF(LLP)WRITE(IU,9) 'SPA2     ',SIZE(SPA2     ),SHAPE(SPA2     )
  SPA2(1:NSPEC2,1:NS2D)=0.0_JPRB
ENDIF

IF (.NOT.ALLOCATED(NGRBSP2)) ALLOCATE(NGRBSP2(NS2D))
IF(LLP)WRITE(IU,9) 'NGRBSP2',SIZE(NGRBSP2),SHAPE(NGRBSP2)

IF(NFD2D > 0) THEN
  IF(PRESENT(YDSP)) THEN
    SPD2D => YDSP%SP2D(1:NSPEC2,1:NFD2D)
    SPSP  => YDSP%SP2D(1:NSPEC2,1)
  ELSE
    SPD2D => SPA2(1:NSPEC2,1:NFD2D)
    SPSP  => SPA2(1:NSPEC2,1)
  ENDIF
  MSPTR_SP = 1
  NGRBSP2(1)=NGRBLNSP
  IF(LRUBC) THEN
    IF(PRESENT(YDSP)) THEN
      SPEVELT1  => YDSP%SP2D(1:NSPEC2,2)
    ELSE
      SPEVELT1  => SPA2(1:NSPEC2,2)
    ENDIF
    SPEVELT1(:)=0.0_JPRB
  ELSE
    IF(PRESENT(YDSP)) THEN
      SPEVELT1  => YDSP%SP2D(1:NSPEC2,1)
    ELSE
      SPEVELT1  => SPA2(1:NSPEC2,1)
    ENDIF
  ENDIF
ENDIF
IF(NFC2D > 0) THEN
  IF(PRESENT(YDSP)) THEN
    SPC2D  => YDSP%SP2D(1:NSPEC2,NFD2D+1:NFD2D+NFC2D)
    SPOR   => YDSP%SP2D(1:NSPEC2,NFD2D+1)
  ELSE
    SPC2D  => SPA2(1:NSPEC2,NFD2D+1:NFD2D+NFC2D)
    SPOR   => SPA2(1:NSPEC2,NFD2D+1)
  ENDIF
  MSPTR_OR = NFD2D+1
  NGRBSP2(NFD2D+1)=NGRBZ
ENDIF

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUALSPA1',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUALSPA1
