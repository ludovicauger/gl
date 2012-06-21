SUBROUTINE ESPAWRAD

!**** *ESPAWRAD* - Write SPAx tables to the SPABCx tables (Adjoint)
!     Purpose :  It saves the original content of SPABCx temporarily
!     -------    in core: there is no I/O scheme developed.

!** Interface :
!   ----------
!              *CALL* *ESPAWRAD
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            None

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        C. Fischer    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 99-12-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC

IMPLICIT NONE

!----------------------------------------------------------------------
!*    2. Save the content of SPA3, SPA2, SPA1:

!    -----------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ESPAWRAD',0,ZHOOK_HANDLE)
SPA3(:,:,:) = SPA3(:,:,:) + SPA3BC(:,:,:)
SPA3BC(:,:,:) = 0.0_JPRB

SPA2(:,:) = SPA2(:,:) + SPA2BC(:,:)
SPA2BC(:,:) = 0.0_JPRB

SPA1(:,:) = SPA1(:,:) + SPA1BC(:,:)
SPA1BC(:,:) = 0.0_JPRB

!----------------------------------------------------------------------

!*    1. Allocate SPA3BC, SPA2BC, SPA1BC
!    -----------------------------------

DEALLOCATE(SPA3BC)

DEALLOCATE(SPA2BC)

DEALLOCATE(SPA1BC)

IF (LHOOK) CALL DR_HOOK('ESPAWRAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPAWRAD
