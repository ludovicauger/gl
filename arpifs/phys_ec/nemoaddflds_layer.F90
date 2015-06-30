SUBROUTINE NEMOADDFLDS_LAYER(YDSURF, &
 ! Input quantities
  & KDIM, SURFL, &
 ! Input/Output quantities
  & PSURF)

!**** *NEMOADDFLDS_LAYER* - Layer routine for flouxes to be coupled with OPA/LIM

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
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------

!-----------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM,    JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, SURF_AND_MORE_TYPE, &
   & SURF_AND_MORE_LOCAL_TYPE

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT (IN)   :: SURFL
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "nemoaddflds.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(YSD_VF=>YDSURF%YSD_VF)
IF (LHOOK) CALL DR_HOOK('NEMOADDFLDS_LAYER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         1.  CALL NEMOADDFLDS
CALL NEMOADDFLDS(KDIM%KSTGLO,KDIM%KIDIA,KDIM%KFDIA, &
  & PSURF%PSD_VF(KDIM%KIDIA:KDIM%KFDIA,YSD_VF%YSST%MP),PSURF%PTSKTI(KDIM%KIDIA:KDIM%KFDIA,1))


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('NEMOADDFLDS_LAYER',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE NEMOADDFLDS_LAYER
