SUBROUTINE ETRMTOS(PPVOR,PPDIV,PPT,PPGFL,PPSP,PPSPD,PPSVD,PPSVDAUX,&
                   &PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,&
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
!                             PPGFL   -  distributed spectral GFL
!                             PPSP    -  distributed surface pressure
!                             PPSPD   -  distributed pressure departure (NHS)
!                             PPSVD   -  distributed vertical divergence (NHS)
!                             PPSVDAUX - distributed auxiliary vert.div. (NHS)
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPGFLG -  GFL columns
!                             PSPSPG  -  surface pressure
!                             PSPSPDG -  pressure departure columns
!                             PSPSVDG -  vertical divergence columns
!                             PSPSVDAUXG - auxiliary vert.div. columns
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
!        00-04-11 C.Fischer Phase with CY22T1_r2 (remove mysendn,mysendv etc)
!        01-03-16 C.Fischer new mpl message passing
!        01-03-16 M.Szczech ozone included
!        02-09-30 P. Smolikova : auxiliary variable for d4 in NH
!        03-04-14 A. Bogatchev : cleaning mis-typing errors after G.R.
!     ------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDIM   , ONLY : NFLEVL
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : NPROC    ,NPRTRV   ,NPRTRN   ,LNHDYN
USE YOMMP    , ONLY : NPRCIDS  ,NPTRSV   ,&
            &NPTRLL   ,MYSETV   ,MYSETN   ,&
            &NPSURF   ,NPSP     ,NSPEC2V  ,MYSETW  ,MYSETM
USE YOMTAG   , ONLY : MTAGMS
USE YOMMPI   , ONLY : MREALT
USE YOM_YGFL , ONLY : YGFL
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN) :: KBUFLEN
REAL(KIND=JPRB),INTENT(IN)  :: PPVOR(:,:),PPDIV(:,:)
REAL(KIND=JPRB),INTENT(IN)  :: PPT(:,:),PPGFL  (:,:,:),PPSP(:)
REAL(KIND=JPRB),INTENT(IN)  :: PPSPD(:,:),PPSVD(:,:)
REAL(KIND=JPRB),INTENT(IN)  :: PPSVDAUX(:,:)
REAL(KIND=JPRB),INTENT(OUT) :: PSPVORG(:,:),PSPDIVG (:,:)
REAL(KIND=JPRB),INTENT(OUT) :: PSPTG (:,:),PSPGFLG(:,:,:)
REAL(KIND=JPRB),INTENT(OUT) :: PSPSPG (:)
REAL(KIND=JPRB),INTENT(OUT) :: PSPSPDG(:,:),PSPSVDG(:,:)
REAL(KIND=JPRB),INTENT(OUT) :: PSPSVDAUXG(:,:)
END SUBROUTINE ETRMTOS
