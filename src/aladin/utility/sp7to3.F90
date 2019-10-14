SUBROUTINE SP7TO3(YDDIMF)

!**** *SP7TO3* - Routine to copy SP7 spectral array to SP3 arrays

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SP7TO3*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      J.-N. Thepaut *ECMWF*
!      Original : 94-01-26

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      A.Bogatchev:  22-Feb-2006 SP7 arrays in YOMSPJB
!      A.Bogatchev:  15-04-2013 NFD2D => YOMDIMF
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMDIMF  , ONLY : TDIMF
!USE YOMSPJB  , ONLY : SPA7
USE YOMCT0   , ONLY : LELAM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMF),INTENT(INOUT):: YDDIMF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SP7TO3',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NFD2D=>YDDIMF%NFD2D)
!     ------------------------------------------------------------------

CALL ABOR1('THIS OPTION IS BROKEN BECAUSE SPA7 HAS BEEN REMOVED.')

!*    1.    COPY SPECTRAL ARRAYS
!           --------------------

!     3-D FIELDS
!SPA3%SP3D(:,:,:) = SPA7%SP3D(:,:,:)

!     2-D FIELDS

!IF (SPA7%NS2D /= 0) THEN
! 2D fields on this V-set)
!  SPA3%SP2D(:,1:NFD2D) = SPA7%SP2D(:,1:NFD2D)
!  SPA3%SP2D(:,NFD2D+1:SPA3%NS2D)=0._JPRB
!ENDIF

!     1-D FIELDS
!IF (LELAM) THEN
!  SPA3%SP1D(:,:) = SPA7%SP1D(:,:)
!ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SP7TO3',1,ZHOOK_HANDLE)
END SUBROUTINE SP7TO3
