SUBROUTINE ADDBGS

!**** *ADDBGS* - Routine to ADD FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ADDBGS*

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
!        Original : 91-02-20
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 95-12-12 by M.Hamrud  : Array syntax for vect. 
!        Modified 98-07-06 E.Andersson  : TOVS control variable
!        Modified 99-06-23 A. Horanyi   : ALADIN - mean wind 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFD2D
USE YOMMP    , ONLY : NPSP
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2    ,&
 & SPA1     ,SP7A1  
USE YOMVAR   , ONLY : LTOVSCV  ,LTSCV
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVBG
USE YOMANCS  , ONLY : RMDI
USE YOMTS    , ONLY : TSCVX    ,TSCVBG

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

!*    1.    ADD THE BACKGROUND TO THE SP3 ARRAYS
!           ------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDBGS',0,ZHOOK_HANDLE)

!     3-D FIELDS
SPA3(:,:,:) = SPA3(:,:,:) + SP7A3(:,:,:)

!     2-D FIELDS
IF(NPSP == 1) THEN
  SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) + SP7A2(:,1:NFD2D)
ENDIF

!     1-D FIELDS
IF (LELAM) THEN
  SPA1(:,:) = SPA1(:,:) + SP7A1(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF(LTOVSCV) THEN
  WHERE(TOVSCVBG(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)+TOVSCVBG(:,:)
ENDIF

!     TS CONTROL VARIABLE
 IF(LTSCV) THEN
   WHERE(TSCVBG(:) /= RMDI) TSCVX(:)=TSCVX(:)+TSCVBG(:)
 ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDBGS',1,ZHOOK_HANDLE)
END SUBROUTINE ADDBGS
