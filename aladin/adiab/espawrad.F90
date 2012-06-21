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
!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YEMSP    , ONLY : SPA1
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC


IMPLICIT NONE


!----------------------------------------------------------------------
!*    2. Save the content of SPA3, SPA2, SPA1:

!    -----------------------------------------------------


SPA3(:,:,:) = SPA3(:,:,:) + SPA3BC(:,:,:)
SPA3BC(:,:,:) = _ZERO_

SPA2(:,:) = SPA2(:,:) + SPA2BC(:,:)
SPA2BC(:,:) = _ZERO_

SPA1(:,:) = SPA1(:,:) + SPA1BC(:,:)
SPA1BC(:,:) = _ZERO_

!----------------------------------------------------------------------

!*    1. Allocate SPA3BC, SPA2BC, SPA1BC
!    -----------------------------------

DEALLOCATE(SPA3BC)

DEALLOCATE(SPA2BC)

DEALLOCATE(SPA1BC)

RETURN
END SUBROUTINE ESPAWRAD
