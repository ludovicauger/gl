SUBROUTINE ADD5TO3

!**** *ADD5TO3* - ROUTINE TO ADD SP3 AND SP5 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *ADD5TO3*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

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


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFD2D    ,LSPO3
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA2     ,SP5A2    ,SPVOR    ,SPDIV    ,&
            &SP5VOR   ,SP5DIV   ,SPT      ,SPQ      ,SPO3     ,&
            &SP5T     ,SP5Q     ,SP5O3
USE YOMJG    , ONLY : LNOQ
USE YEMSP    , ONLY : SPA1     ,SP5A1
USE YOMCT0   , ONLY : LELAM


IMPLICIT NONE

!     ------------------------------------------------------------------

!*    1.    ADD SP5Ax to SPAx.
!           ------------------

SPVOR(:,:) = SPVOR(:,:) + SP5VOR(:,:)
SPDIV(:,:) = SPDIV(:,:) + SP5DIV(:,:)
SPT(:,:)   = SPT(:,:)   + SP5T(:,:)

IF (.NOT.LNOQ) THEN
  SPQ(:,:) = SPQ(:,:) + SP5Q(:,:)
ENDIF

IF (LSPO3) THEN
  SPO3(:,:) = SPO3(:,:) + SP5O3(:,:)
ENDIF

IF(NPSP == 1) THEN
  SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) + SP5A2(:,1:NFD2D)
ENDIF

IF (LELAM) SPA1(:,:) = SPA1(:,:) + SP5A1(:,:)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ADD5TO3
