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
!----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YEMSP    , ONLY : SPA1
      USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC

      IMPLICIT LOGICAL (L)

!----------------------------------------------------------------------

!*    1. Allocate SPA3BC, SPA2BC, SPA1BC
!    -----------------------------------

      ALLOCATE(SPA3BC(NFLSUR,NSPEC2,NS3D))

      ALLOCATE(SPA2BC(NSPEC2,NS2D))

      ALLOCATE(SPA1BC(NFLSUR,2))


!----------------------------------------------------------------------
!*    2. Save the content of SPA3, SPA2, SPA1:

!    -----------------------------------------------------


      SPA3BC(:,:,:) = SPA3(:,:,:)

      SPA2BC(:,:) = SPA2(:,:)

      SPA1BC(:,:) = SPA1(:,:)

      RETURN
      END SUBROUTINE ESPAWR
