SUBROUTINE ETRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,&
                  &PSPSPDG,PSPSVDG,PSPSVDAUXG,PPVOR,PPDIV,PPT,&
        	  &PPQ,PPO3,PPSP,PPSPD,PPSVD,PPSVDAUX,KBUFLEN)

!**** *etrstom * - transposition from vertical to horizontal spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.


!**   Interface.
!     ----------
!        *call* *etrstom

!        Explicit arguments : PSPVORG - vorticity columns
!        -------------------- PSPDIVG - divergence columns
!                             PSPTG   - temperature columns
!                             PSPQG   - specific humidity columns
!                             PSPO3G  - thermodynamical ozone columns
!                             PSPSPG  - surface pressure
!                             PSPSPDG - pressure departure columns (NHS)
!                             PSPSVDG - pseudo-vertical divergence columns (NHS)
!                             PSPSVDAUXG - auxiliary pseudo-vert.div.columns (NH)
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPQ     - distributed humidity
!                             PPO3    - distributed ozone
!                             PPSP    - distributed surface pressure
!                             PPSPD   - distributed pressure departure
!                             PPSVD   - distributed pseudo-vertical divergence
!                             PPSVDAUX - distr.auxiliary variable for vert.
!                                       divergence in NH (NVDVAR=4)
!                             KBUFLEN - size of communication buffer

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
!        00-04-11 C.Fischer Phase with CY22T1_r2 (remove mysendn etc)
!        01-03-30 M.Szczech Ozone introduced
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,LGPQ     ,LSPO3
USE YOMCT0   , ONLY : NPROC    ,NPRTRN   ,NPRTRV   ,LNHDYN
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,&
           &NUMLL    ,NPTRLL   ,&
           &MYSETV   ,MYSETN   ,&
           &NPSURF   ,NPSP     ,NSPEC2V ,MYSETW   ,MYSETM
USE YOMTAG   , ONLY : MTAGSM
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBUFLEN



REAL_B,INTENT(IN) :: PSPVORG(:,:), PSPDIVG(:,:)
REAL_B,INTENT(IN) :: PSPTG  (:,:), PSPQG  (:,:)
REAL_B,INTENT(IN) :: PSPO3G(:,:), PSPSPG (:)
REAL_B,INTENT(IN) :: PSPSPDG(:,:),PSPSVDG(:,:)
REAL_B,INTENT(IN) :: PSPSVDAUXG(:,:)

REAL_B,INTENT(OUT) :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(OUT) :: PPT  (:,:),PPQ  (:,:)
REAL_B,INTENT(OUT) :: PPO3 (:,:),PPSP (:)
REAL_B,INTENT(OUT) :: PPSPD(:,:),PPSVD(:,:)
REAL_B,INTENT(OUT) :: PPSVDAUX(:,:)
END SUBROUTINE ETRSTOM
