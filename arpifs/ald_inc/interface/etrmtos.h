SUBROUTINE ETRMTOS(PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,PPSPD,PPSVD,PPSVDAUX,&
                  &PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,&
                  &PSPSPDG,PSPSVDG,PSPSVDAUXG,KBUFLEN)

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
!                             PPO3    -  distributed ozone
!                             PPSP    -  distributed surface pressure
!                             PPSPD   -  distributed pressure departure (NHS)
!                             PPSVD   -  distributed vertical divergence (NHS)
!                             PPSVDAUX - distr.auxiliary vert.divergence (NHS)
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPQG   -  humidity columns
!                             PSPO3G  -  thermodynamical ozone columns
!                             PSPSPG  -  surface pressure
!                             PSPSPDG -  pressure departure columns
!                             PSPSVDG -  vertical divergence columns
!                             PSPSVDAUXG - auxiliary vert.divergence columns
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
!        00-04-11 F.Fischer Phase with CY22T1_r2 (remove mysendn,mysendv etc)
!        01-03-30 M.Szczech Ozon introduced
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,LGPQ     ,LSPO3
USE YOMCT0   , ONLY : NPROC    ,NPRTRV   ,NPRTRN   ,LNHDYN
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,&
           &NPTRLL   ,MYSETV   ,MYSETN   ,&
           &NPSURF   ,NPSP     ,NSPEC2V  ,MYSETW  ,MYSETM
USE YOMTAG   , ONLY : MTAGMS
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBUFLEN



REAL_B,INTENT(IN)  :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(IN)  :: PPT(:,:),PPQ(:,:),PPSP(:)
REAL_B,INTENT(IN)  :: PPO3(:,:)
REAL_B,INTENT(IN)  :: PPSPD(:,:),PPSVD(:,:)
REAL_B,INTENT(IN)  :: PPSVDAUX(:,:)
REAL_B,INTENT(OUT) :: PSPVORG(:,:),PSPDIVG (:,:)
REAL_B,INTENT(OUT) :: PSPTG (:,:),PSPQG (:,:)
REAL_B,INTENT(OUT) :: PSPO3G (:,:),PSPSPG (:)
REAL_B,INTENT(OUT) :: PSPSPDG(:,:),PSPSVDG(:,:)
REAL_B,INTENT(OUT) :: PSPSVDAUXG(:,:)
END SUBROUTINE ETRMTOS
