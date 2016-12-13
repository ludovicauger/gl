SUBROUTINE DEALSPA(YDSP)

!**** *DEALSPA*   - Routine to release spectral arrays

!     Purpose.
!     --------
!           To deallocate spectral arrays
!**   Interface.
!     ----------
!        *CALL* *DEALSPA

!        Explicit arguments :
!        --------------------
!        None.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by FREEMEM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      R. El Khatib *METEO-FRANCE*
!      Original : 95-09-28

!     Modifications.
!     --------------
!      Modified 02-09-30 by P.Smolikova : add deallocations for d4 in NH
!      Modified 03-09-30 by C. Fischer:deallocate mean wind profiles
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      M. Jidane : 05-04-2006 : add deallocation of GP7A3
!     M. Fisher   7-March-2012 Use DEALLOCATE_IF_ASSOCIATED
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPASAVE, SPVOR_FLT, SPDIV_FLT
USE YOMSP5   , ONLY : SPA5
USE YOMSPJB  , ONLY : BACKGROUND, DEALLOCATE_BACKGROUND, SPA7
USE YOMGRIB, ONLY: NGRBSP3
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), DEALLOCATE_SPEC

IMPLICIT NONE

TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALSPA',0,ZHOOK_HANDLE)

!      ----------------------------------------------------------------

!*       1.    RELEASE SPECTRAL ARRAYS
!              -----------------------

CALL DEALLOCATE_SPEC(YDSP)
CALL DEALLOCATE_SPEC(SPASAVE)

CALL DEALLOCATE_SPEC(SPA5)
CALL DEALLOCATE_SPEC(SPA7)
CALL DEALLOCATE_BACKGROUND(BACKGROUND)
NULLIFY(BACKGROUND)

IF(ASSOCIATED(SPVOR_FLT)) NULLIFY(SPVOR_FLT)
IF(ASSOCIATED(SPDIV_FLT)) NULLIFY(SPDIV_FLT)

IF (ALLOCATED(NGRBSP3)) DEALLOCATE(NGRBSP3)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALSPA',1,ZHOOK_HANDLE)
END SUBROUTINE DEALSPA
