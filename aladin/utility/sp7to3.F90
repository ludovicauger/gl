SUBROUTINE SP7TO3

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
!        J.-N. Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-01-26
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-15 M.Hamrud  Prep. for dist.mem.
!        Modified : 97-05    G. Gregoric and S. Issara 3DVAR ALADIN
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        A.Bogatchev:  22-Feb-2006 SP7 arrays in YOMSPJB
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFD2D
USE YOMSP    , ONLY : SPA3,    SPA2,    SPA1
USE YOMSPJB  , ONLY : SP7A3,   SP7A2,   SP7A1
USE YOMCT0   , ONLY : LELAM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SP7TO3',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    COPY SPECTRAL ARRAYS
!           --------------------

!     3-D FIELDS
SPA3(:,:,:) = SP7A3(:,:,:)

!     2-D FIELDS
SPA2(:,1:NFD2D) = SP7A2(:,1:NFD2D)

!     1-D FIELDS
IF (LELAM) THEN
  SPA1(:,:) = SP7A1(:,:)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SP7TO3',1,ZHOOK_HANDLE)
END SUBROUTINE SP7TO3
