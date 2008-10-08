SUBROUTINE ESPAWR

!**** *ESPAWR* - Write SPAx tables to the SPABCx tables
!     Purpose :  It saves the original content of SPAx temporarily
!     -------    in core: there is no I/O scheme developed.

!** Interface :
!   ----------
!              *CALL* *ESPAWR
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
!        R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 95-02-26
!        Modified : 95-06-09  F90-LD
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC

!----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPAWR',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!*    1. Allocate SPA3BC, SPA2BC, SPA1BC
!    -----------------------------------

ALLOCATE(SPA3BC(NFLSUR,NSPEC2,NS3D))

ALLOCATE(SPA2BC(NSPEC2,NS2D))

ALLOCATE(SPA1BC(NFLSUR,2))

!----------------------------------------------------------------------

!*    2. Save the content of SPA3, SPA2, SPA1:
!    -----------------------------------------

SPA3BC(:,:,:) = SPA3(:,:,:)

SPA2BC(:,:) = SPA2(:,:)

SPA1BC(:,:) = SPA1(:,:)

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPAWR',1,ZHOOK_HANDLE)
END SUBROUTINE ESPAWR
