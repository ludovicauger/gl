SUBROUTINE ACCNEMOFLUX_LAYER(YDSURF, &
 ! Input quantities
  & YDMCC,KDIM, SURFL, &
 ! Input/Output quantities
  & PSURF, FLUX)

!**** *ACCNEMOFLUX_LAYER* - Layer routine for flouxes to be coupled with OPA/LIM

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! SURFL    : Derived variable for local surface quantities 

!     ==== Input/output ====
! PSURF    : Derived variables for general surface quantities
! FLUX     : Derived variable for fluxes


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 10-Apr-2013 F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE YOMMCC             , ONLY : TMCC
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM,    JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, SURF_AND_MORE_TYPE, FLUX_TYPE,  &
   & SURF_AND_MORE_LOCAL_TYPE

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(TMCC)  ,INTENT(INOUT) :: YDMCC
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT (IN)   :: SURFL
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "accnemoflux.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ACCNEMOFLUX_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YSD_VD=>YDSURF%YSD_VD)
CALL ABOR1('ACCNEMOFLUX_LAYER IS OBSOLETE AND SHOULD NOT BE CALLED')

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ACCNEMOFLUX_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE ACCNEMOFLUX_LAYER
