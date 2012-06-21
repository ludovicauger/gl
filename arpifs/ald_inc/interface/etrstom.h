SUBROUTINE ETRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,&
                   &PSPSPDG,PSPSVDG,PSPSVDAUXG,&
                   &PPVOR,PPDIV,PPT,PPGFL,PPSP,PPSPD,PPSVD,&
                   &PPSVDAUX,KBUFLEN)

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
!                             PSPGFLG - GFL columns
!                             PSPSPG  - surface pressure
!                             PSPSPDG - pressure departure columns (NHS)
!                             PSPSVDG - pseudo-vertical divergence columns (NHS)
!                             PSPSVDAUXG - auxiliary vert.div. columns (NHS)
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPGFL   - distributed humidity
!                             PPSP    - distributed surface pressure
!                             PPSPD   - distributed pressure departure
!                             PPSVD   - distributed pseudo-vertical divergence
!                             PPSVDAUX - auxiliary distr. vert. div.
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
!        01-03-16 C.Fischer new mpl message passing
!        01-03-16 M. Szczech thermodynamical ozone
!        02-09-30 P. Smolikova : auxiliary variable for d4 in NH
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : NPROC    ,NPRTRN   ,NPRTRV   ,LNHDYN
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,&
            &NUMLL    ,NPTRLL   ,&
            &MYSETV   ,MYSETN   ,&
            &NPSURF   ,NPSP     ,NSPEC2V ,MYSETW   ,MYSETM
USE YOMTAG   , ONLY : MTAGSM
USE YOMMPI   , ONLY : MREALT
USE YOM_YGFL , ONLY : YGFL
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) :: KBUFLEN
REAL_B,INTENT(IN) :: PSPVORG(:,:), PSPDIVG(:,:)
REAL_B,INTENT(IN) :: PSPTG  (:,:), PSPGFLG(:,:,:) 
REAL_B,INTENT(IN) :: PSPSPG (:)
REAL_B,INTENT(IN) :: PSPSPDG(:,:),PSPSVDG(:,:)
REAL_B,INTENT(IN) :: PSPSVDAUXG(:,:)
REAL_B,INTENT(OUT) :: PPVOR(:,:),PPDIV(:,:)
REAL_B,INTENT(OUT) :: PPT  (:,:),PPGFL(:,:,:)
REAL_B,INTENT(OUT) :: PPSP (:)
REAL_B,INTENT(OUT) :: PPSPD(:,:),PPSVD(:,:)
REAL_B,INTENT(OUT) :: PPSVDAUX(:,:)
END SUBROUTINE ETRSTOM
