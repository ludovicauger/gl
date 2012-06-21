SUBROUTINE ADD5TO3

!**** *ADD5TO3* - ROUTINE TO ADD SP3 AND SP5 SPECTRAL ARRAYS

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        W. HECKLEY  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-02-20
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 95-12-12 by M.Hamrud  : Array syntax for vect. 
!        Modified 97-12-01 by E.Holm    : Ozone included
!        C. Fischer 00-06-20: add mean wind for LAM
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFD2D
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA2     ,SP5A2    ,SPVOR    ,SPDIV    ,&
 & SP5VOR   ,SP5DIV   ,SPT      ,SPGFL   ,&
 & SP5T     ,SP5GFL   ,SPA1     ,SP5A1  
USE YOMCT0   , ONLY : LELAM

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

!*    1.    ADD SP5Ax to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('ADD5TO3',0,ZHOOK_HANDLE)
SPVOR(:,:) = SPVOR(:,:) + SP5VOR(:,:)
SPDIV(:,:) = SPDIV(:,:) + SP5DIV(:,:)
SPT(:,:)   = SPT(:,:)   + SP5T(:,:)
SPGFL(:,:,:)   = SPGFL(:,:,:)   + SP5GFL(:,:,:)

IF(NPSP == 1) SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) + SP5A2(:,1:NFD2D)

IF (LELAM) SPA1(:,:) = SPA1(:,:) + SP5A1(:,:)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD5TO3',1,ZHOOK_HANDLE)
END SUBROUTINE ADD5TO3
