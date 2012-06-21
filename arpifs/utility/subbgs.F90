SUBROUTINE SUBBGS

!**** *TRJDIFS* - Routine to subtract the background

!     Purpose.
!     --------
!*          DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SP3) AND
!*          THE BACKGROUND (CURRENTLY IN SP7), STORING THE RESULTS IN SP3

!**   Interface.
!     ----------
!        *CALL* *SUBBGS*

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
!        W. HECKLEY  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-01-08
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-06-06 L. Isaksen - Adapted for Message Passing
!        Modified : 98-07-06 E.Andersson- TOVS control variable
!        Modified : 03-09-29 C. Fischer - add Aladin mean wind
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning

!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFD2D
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2    ,&
 & SPA1     ,SP7A1  
USE YOMVAR   , ONLY : LTOVSCV  ,LTSCV
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVBG
USE YOMANCS  , ONLY : RMDI
USE YOMTS    , ONLY : TSCVX    ,TSCVBG

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SP3) AND
!*          THE BACKGROUND (CURRENTLY IN SP7), STORING THE RESULTS IN SP3.
!           ----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBBGS',0,ZHOOK_HANDLE)

!     3-D FIELDS
SPA3(:,:,:) = SPA3(:,:,:) - SP7A3(:,:,:)

!     2-D FIELDS
SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP7A2(:,1:NFD2D)

!     1-D FIELDS (LAM)
IF (LELAM) THEN
  SPA1(:,:) = SPA1(:,:) - SP7A1(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF(LTOVSCV) THEN
  WHERE(TOVSCVBG(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)-TOVSCVBG(:,:)
ENDIF

!     TS CONTROL VARIABLE
 IF(LTSCV) THEN
   WHERE(TSCVBG(:) /= RMDI) TSCVX(:)=TSCVX(:)-TSCVBG(:)
 ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBBGS',1,ZHOOK_HANDLE)
END SUBROUTINE SUBBGS
