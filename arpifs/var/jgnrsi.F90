SUBROUTINE JGNRSI

!**** *JGNRSI*   - DE-NORMALISATION OF
!*                 BACKGROUND ERRORS IN SPECTRAL SPACE

!     PURPOSE.
!     --------

!        DE-NORMALISATION OF
!        BACKGROUND ERRORS IN SPECTRAL SPACE

!**   INTERFACE.
!     ----------

!        *CALL* *JGNRS*

!     METHOD.
!     -------
!         Multiply by sigmas (autoadjoint operator)

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL    93-01-06.
!        F. Bouttier 94-10-10  Split JGNRS->JGNRS/JGNRSI,
!                                     suppress JGNRSAD
!        L. Isaksen  95-06-06  Reordering of spectral arrays
!        Mats Hamrud 95-12-15  Remove NFGM .ne. 1, cleaning
!        L. Isaksen  96-05-05  Adapted for Message Passing
!        M. Fisher   01:08:96 - Normalize vorticity and divergence with
!                               vorticity errors rather than wind errors
!        E. Holm     97-08-20  Ozone included
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPO3     ,SPSP
USE YOMJG    , ONLY : FCEMN
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILV, JLV

!     ------------------------------------------------------------------

!*    1.    DE-NORMALISATION BY BACKGROUND ERRORS
!           -------------------------------------

DO JLV=1,NFLEVL
  ILV=MYLEVS(JLV)
  SPVOR(JLV,:) = SPVOR(JLV,:)*FCEMN%VO(ILV)
  SPDIV(JLV,:) = SPDIV(JLV,:)*FCEMN%D (ILV)
  SPT(  JLV,:) = SPT(  JLV,:)*FCEMN%TU(ILV)
  SPQ(  JLV,:) = SPQ(  JLV,:)*FCEMN%Q (ILV)
  IF (YO3%LSP) SPO3(JLV,:) = SPO3(JLV,:)*FCEMN%O3(ILV)
ENDDO
IF (NPSP == 1) THEN
  SPSP(:) = SPSP(:)*FCEMN%PSU
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGNRSI
