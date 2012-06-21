SUBROUTINE JGNRSI(LDTOUQ)

!**** *JGNRSI*   - DE-NORMALISATION OF
!*                 BACKGROUND ERRORS IN SPECTRAL SPACE

!     PURPOSE.
!     --------

!        DE-NORMALISATION OF
!        BACKGROUND ERRORS IN SPECTRAL SPACE

!**   INTERFACE.
!     ----------

!        *CALL* *JGNRS*

!        INPUT:
!          LDTOUQ : .TRUE. the Q field is modified
!                  .FALSE. the Q field is not touched

!        OUTPUT:

!     METHOD.
!     -------
!         Multiply by sigmas (autoadjoint operator)


!     EXTERNALS.
!     ----------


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

USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2   ,LSPO3
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPO3     ,SPSP
USE YOMJG    , ONLY : LNOQ     ,NFCEMVO  ,NFCEMD   ,&
            &NFCEMTU  ,NFCEMQ   ,NFCEMO3  ,NFCEMZ   ,FCEMN    ,&
            &FCEMNPU
USE YOMMP    , ONLY : MYLEVS   ,NPSP



IMPLICIT NONE


LOGICAL LDTOUQ

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILV, JLV


!     ------------------------------------------------------------------

!*    1.    DE-NORMALISATION BY BACKGROUND ERRORS
!           -------------------------------------

DO JLV=1,NFLEVL
  ILV=MYLEVS(JLV)
  SPVOR(JLV,:) = SPVOR(JLV,:)*FCEMN(ILV,NFCEMVO)
  SPDIV(JLV,:) = SPDIV(JLV,:)*FCEMN(ILV,NFCEMD)
  SPT(  JLV,:) = SPT(  JLV,:)*FCEMN(ILV,NFCEMTU)
  IF (LDTOUQ .AND. .NOT.LNOQ) THEN
    SPQ(JLV,:) = SPQ(JLV,:)*FCEMN(ILV,NFCEMQ)
  ENDIF
  IF (LSPO3) THEN
    SPO3(JLV,:) = SPO3(JLV,:)*FCEMN(ILV,NFCEMO3)
  ENDIF
ENDDO
IF (NPSP == 1) THEN
  SPSP(:) = SPSP(:)*FCEMNPU
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGNRSI
