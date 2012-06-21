SUBROUTINE ETRMTOS(PPVOR,PPDIV,PPT,PPQ,PPSP,PPSPD,PPSVD,&
                  &PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,&
                  &PSPSPDG,PSPSVDG,KBUFLEN)

!**** *etrmtos * - transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.


!**   Interface.
!     ----------
!        *call* *etrmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPQ     -  distributed humidity
!                             PPSP    -  distributed surface pressure
!                             PPSPD   -  distributed pressure departure (NHS)
!                             PPSVD   -  distributed vertical divergence (NHS)
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPQG   -  humidity columns
!                             PSPSPG  -  surface pressure
!                             PSPSPDG -  pressure departure columns
!                             PSPSVDG -  vertical divergence columns
!                             KBUFLEN -  size of communication buffer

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
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original: 96-05-17
!        98-07_10 J. Boutahar Phasing with cy19 of arpege IFS
!        98-12-09 C.Fischer Phasing with CY20 (removal of NPROCB etc ...)
!        99-11-03 C.Fischer Phasing with CY21T2_r5 (OpenMP + barrier)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,LGPQ
USE YOMCT0   , ONLY : NPROC    ,NPRTRV   ,LNHDYN
USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,&
           &NPTRLL   ,MYSETV   ,MYSETN   ,&
           &MYSENDV  ,MYRECVV  ,MYSENDSETV,MYRECVSETV,&
           &MYSENDN  ,MYRECVN  ,MYSENDSETN,MYRECVSETN,&
           &NPSURF   ,NPSP     ,NSPEC2V
USE YOMTAG   , ONLY : MTAGMS
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBUFLEN



REAL_B,INTENT(IN)  :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(IN)  :: PPT(:,:),PPQ(:,:),PPSP(:)
REAL_B,INTENT(IN)  :: PPSPD(:,:),PPSVD(:,:)
REAL_B,INTENT(OUT) :: PSPVORG(:,:),PSPDIVG (:,:)
REAL_B,INTENT(OUT) :: PSPTG (:,:),PSPQG (:,:)
REAL_B,INTENT(OUT) :: PSPSPG (:)
REAL_B,INTENT(OUT) :: PSPSPDG(:,:),PSPSVDG(:,:)
END SUBROUTINE ETRMTOS
