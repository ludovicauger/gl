SUBROUTINE  AER2MASSDIA_LAYER (  KDIM, PAUX, PSURF, GEMSL )

!**** *AER2MASSDIA_LAYER  - routine filling extra fields ofor chem_massdia with aerosol 

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! state    : Derived variable for model state 

!     ==== Input/output ====
! PSURF    : Derived variables for general surface quantities
! SURFL    : Derived variables for local surface quantities
! GEMSL    : Derived variable for local GEMS quantities.



!        IMPLICIT ARGUMENTS :   NONE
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
!      Original : 2013-11-03  J. Flemming  ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, AUX_TYPE, SURF_AND_MORE_TYPE ,&
  &   GEMS_LOCAL_TYPE
USE YOMPHY2  , ONLY : YRPHY2

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "aer2massdia.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('AER2MASSDIA_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

CALL AER2MASSDIA  &
  &( KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV, KDIM%KVCLIS, GEMSL%ITRAC, GEMSL%ICHEM, GEMSL%IAERO, &
  &  TSPHY ,  KDIM%KFLDX  , KDIM%KFLDX2 , KDIM%KLEVX, &
  &  PSURF%PSD_XA ,PAUX%PAPRS, GEMSL%ZAERDDP, GEMSL%ZAERSDM, GEMSL%ZAERSRC)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AER2MASSDIA_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE AER2MASSDIA_LAYER
