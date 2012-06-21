SUBROUTINE TRMTOS(PPVOR,PPDIV,PPT,PPGFL,PPSP,PSPVORG,PSPDIVG,&
                  &PSPTG,PSPGFLG,PSPSPG,KTYPE,LDFULLM)

!**** *trmtos * - Transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.
!              This is done during the spectral space calculations.
!              This routine is the inverse of TRSTOM.


!**   Interface.
!     ----------
!        *call* *trmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPGFL   -  distributed spectral GFL
!                             PPSP    -  distributed surface pressure
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPGFLG -  GFL columns
!                             PSPSPG  -  surface pressure
!                             KTYPE   -  1=transpose all fields
!                                        2=transpose T and Ps
!                                        3=do NOT transpose Ps
!                                        4=transpose only Div, T and Ps
!                             LDFULLM -  .T. if full m-columns are used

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
!        L. Isaksen : 96-02-20 NFLSURL,NFLSURG -> NFLSUR,NFLEVG
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block ,change data strucure
!        L. Isaksen : 96-12-12 New KTYPE added
!        E. Holm    : 97-08-20 Ozone included
!        D.Dent     : 00-09-01  MPE to MPL conversion
!        D.Salmond  : 01-11-23 LIMP_NOOLAP Option for non-overlapping message
!                             passing and buffer packing
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG
USE YOMCT0   , ONLY : NPROC    ,NPRTRV   ,NPRTRN   ,NPRTRW
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,NCOMBFLEN, &
            &MYSETV   ,MYSETN   ,NPTRSVF  ,NPTRLL   ,&
            &NPSURF   ,NPSP     ,NSPEC2V  ,NSPEC2VF ,&
            &MYSETW   ,MYSETM   ,MYPROC   ,LIMP     ,LIMP_NOOLAP
USE YOMTAG   , ONLY : MTAGMS
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL
USE MPL_MODULE

IMPLICIT NONE


INTEGER_M,INTENT(IN) :: KTYPE
LOGICAL,INTENT(IN) :: LDFULLM

REAL_B,INTENT(IN)    :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(IN)    :: PPT  (:,:),PPGFL  (:,:,:)
REAL_B,INTENT(IN)    :: PPSP (:)
REAL_B,INTENT(OUT)   :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(OUT)   :: PSPTG  (:,:),PSPGFLG(:,:,:)
REAL_B,INTENT(OUT)   :: PSPSPG (:)


END SUBROUTINE TRMTOS
