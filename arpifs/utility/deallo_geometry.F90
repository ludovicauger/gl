SUBROUTINE DEALLO_GEOMETRY

!**** *DEALLO_GEOMETRY * - Routine to deallocate space for model geometry

!     Purpose.
!     --------
!           Deallocate space for the modeel geometry.

!**   Interface.
!     ----------
!        *CALL* *DEALLO_GEOMETRY*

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
!        T. Wilhelmsson ECMWF
!        Original : 2013-09-26

!     Modifications.
!     --------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVERT  , ONLY : YRVAB, YRVETA, YRVFE
USE YOMSTA   , ONLY : YRSTA
USE YOMSTADLR, ONLY : YRSTADLR
USE YOMLAP   , ONLY : YRLAP
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMMP    , ONLY : YRMP
USE YOMGEM   , ONLY : YRGEM
USE YOMCSGEOM, ONLY : YRCSGEOM, YRCSGEOM_NB, YRCSGEOMAD, YRCSGEOMAD_NB, &
 & DEALLO_TCSGEOM, DEALLO_TCSGEOM_NB
USE YOMGSGEOM, ONLY : YRGSGEOM, YRGSGEOM_NB, YRGSGEOMAD, YRGSGEOMAD_NB, &
 & DEALLO_TGSGEOM, DEALLO_TGSGEOM_NB
USE YOMOROG  , ONLY : YROROG

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALLO_GEOMETRY',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

IF (ASSOCIATED(YRVAB ))   DEALLOCATE(YRVAB )
IF (ASSOCIATED(YRVETA))   DEALLOCATE(YRVETA)
IF (ASSOCIATED(YRVFE ))   DEALLOCATE(YRVFE )
IF (ASSOCIATED(YRSTA))    DEALLOCATE(YRSTA)
IF (ASSOCIATED(YRSTADLR)) DEALLOCATE(YRSTADLR)
IF (ASSOCIATED(YRLAP))    DEALLOCATE(YRLAP)
IF (ASSOCIATED(YRCSGLEG)) DEALLOCATE(YRCSGLEG)
IF (ASSOCIATED(YRDIM))    DEALLOCATE(YRDIM)
IF (ASSOCIATED(YRDIMV))   DEALLOCATE(YRDIMV)
IF (ASSOCIATED(YRMP))     DEALLOCATE(YRMP)
IF (ASSOCIATED(YRGEM))    DEALLOCATE(YRGEM)
IF (ASSOCIATED(YROROG))   DEALLOCATE(YROROG)

CALL DEALLO_TCSGEOM(YRCSGEOM)
CALL DEALLO_TCSGEOM_NB(YRCSGEOM_NB)
CALL DEALLO_TCSGEOM(YRCSGEOMAD)
CALL DEALLO_TCSGEOM_NB(YRCSGEOMAD_NB)
CALL DEALLO_TGSGEOM(YRGSGEOM)
CALL DEALLO_TGSGEOM_NB(YRGSGEOM_NB)
CALL DEALLO_TGSGEOM(YRGSGEOMAD)
CALL DEALLO_TGSGEOM_NB(YRGSGEOMAD_NB)

IF (LHOOK) CALL DR_HOOK('DEALLO_GEOMETRY',1,ZHOOK_HANDLE)

END SUBROUTINE DEALLO_GEOMETRY
