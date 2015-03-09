SUBROUTINE SUALSPA

!**** *SUALSPA * - Routine to allocate space for SPA3

!     Purpose.
!     --------
!           Allocate space for SPA3

!**   Interface.
!     ----------
!        *CALL* *SUALSPA*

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-26

!     Modifications.
!     --------------
!      R. El Khatib  01-08-20 make Ozone pointer point somewhere in any case for safety
!      P.Smolikova 02-09-30 SPA3AUX allocation for d4 in NH
!      M.Hamrud   03-08-01 GFL introduction
!      C.Fischer  03-09-30 Aladin mean wind profiles spa1
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      G.Radnoti  04-03-19 nflevg becomes nflevl for Aladin B-level
!      R.Brozkova 05-07-17 "X" part of div.: SPNHX to NFTHER (prev. SPVDAUX)
!      R. El Khatib  04-Jul-2014 LDALLOC_SPEC : temporary optional key to have the input
!       structure allocated with alloc_spec, making the structure fully
!       compatible with spectral_fields_mod tools. Default is .TRUE. if not present.
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LALLOPR
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSP    , ONLY : SPVOR_FLT, SPDIV_FLT
USE YOMLUN   , ONLY : NULOUT
USE YOMDYNA  , ONLY : LGRADSP
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED

!     ------------------------------------------------------------------

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUALSPA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CALL DEALLOCATE_IF_ASSOCIATED(SPVOR_FLT)
CALL DEALLOCATE_IF_ASSOCIATED(SPDIV_FLT)

IF( LGRADSP ) THEN
  ALLOCATE(SPVOR_FLT(1:YRDIMV%NFLSUR,1:YRDIM%NSPEC2))
  ALLOCATE(SPDIV_FLT(1:YRDIMV%NFLSUR,1:YRDIM%NSPEC2))
  IF (NPRINTLEV >= 1.OR. LALLOPR) THEN
    WRITE(NULOUT,9990) 'SPVOR_FLT     ',SIZE(SPVOR_FLT     ),SHAPE(SPVOR_FLT  )
    WRITE(NULOUT,9990) 'SPDIV_FLT     ',SIZE(SPDIV_FLT     ),SHAPE(SPDIV_FLT  )
  ENDIF
ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALSPA',1,ZHOOK_HANDLE)
END SUBROUTINE SUALSPA
