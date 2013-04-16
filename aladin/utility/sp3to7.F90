SUBROUTINE SP3TO7

!**** *SP3TO7* - Routine to copy SP3 spectral array to SP7 arrays

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SP3TO7*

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
!        none

!     Author.
!     -------
!        C. Fischer    * Meteo-France / CNRM / GMAP *

!     Modifications.
!     --------------
!        Original : 98-12-02
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        A.Bogatchev   22-Feb-2006 SP7 arrays in YOMSPJB
!        A.Bogatchev   15-04-2013 NFD2D => YOMDIMF
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIMF  , ONLY : NFD2D 
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1  
USE YOMSPJB  , ONLY : SP7A3    ,SP7A2    ,SP7A1
USE YOMCT0   , ONLY : LELAM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SP3TO7',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    COPY SPECTRAL ARRAYS
!           --------------------

!     3-D FIELDS
SP7A3(:,:,:) = SPA3(:,:,:)

!     2-D FIELDS
SP7A2(:,1:NFD2D) = SPA2(:,1:NFD2D)

!     1-D FIELDS
IF (LELAM) THEN
  SP7A1(:,:) = SPA1(:,:)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SP3TO7',1,ZHOOK_HANDLE)
END SUBROUTINE SP3TO7
