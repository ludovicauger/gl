SUBROUTINE TRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,&
                  &PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,&
                  &KTYPE,LDFULLM,LDNEEDPS)

!**** *trstom * - Transposition from vertical to horizontal spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.
!              This routine is called during the spectral computations.
!              This routine is the inverse of TRMTOS.


!**   Interface.
!     ----------
!        *call* *trstom(...)

!        Explicit arguments : PSPVORG - vorticity columns
!        -------------------- PSPDIVG - divergence columns
!                             PSPTG   - temperature columns
!                             PSPQG   - humidity columns
!                             PSPO3G  - ozone columns
!                             PSPSPG  - surface pressure
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPQ     - distributed humidity
!                             PPO3    - distributed ozone
!                             PPSP    - distributed surface pressure
!                             KTYPE   - 1=transpose all fields
!                                       2=transpose T and Ps
!                                       3=do NOT transpose Ps
!                                       4=transpose only Div, T and Ps
!                             LDFULLM -  .T. if full m-columns are used
!                             LDNEEDPS-  .T. if all PE's recv Ps

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original   : 95-10-01 
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block, change data structure
!        L. Isaksen : 96-12-12 New KTYPE added
!        E. Holm    : 97-08-20 Ozone included
!        C. Fischer : 98-12-09 Remove doubly-used arrays npsurf, npsp for cy20
!        D.Dent     : 00-09-01  MPE to MPL conversion
!        D.Salmond  : 01-11-23 LIMP_NOOLAP Option for non-overlapping message
!                             passing and buffer packing
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
USE YOMCT0   , ONLY : NPROC    ,NPRTRN,  NPRTRV,  NPRTRW
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,NCOMBFLEN,   &
            &NPTRSVF  ,NUMLL    ,NPTRLL   ,&
            &NPSURF   ,NPSP     ,MYSETV    ,MYSETN    ,&
            &NSPEC2V   ,NSPEC2VF,MYSETW    ,MYSETM   ,MYPROC   ,&
            &LIMP      ,LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGSM
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE


IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KTYPE
LOGICAL,INTENT(IN) :: LDFULLM,LDNEEDPS

REAL_B,INTENT(IN)    :: PSPVORG(:,:), PSPDIVG(:,:)
REAL_B,INTENT(IN)    :: PSPTG  (:,:), PSPQG  (:,:)
REAL_B,INTENT(IN)    :: PSPO3G (:,:), PSPSPG (:)

REAL_B,INTENT(OUT)   :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(OUT)   :: PPT  (:,:),PPQ  (:,:)
REAL_B,INTENT(OUT)   :: PPO3 (:,:),PPSP (:)


END SUBROUTINE TRSTOM
