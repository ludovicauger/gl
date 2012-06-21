      SUBROUTINE ETRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                   PSPSPDG,PSPSVDG,
     &                   PPVOR,PPDIV,PPT,PPQ,PPSP,PPSPD,PPSVD,KBUFLEN)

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
!                             PSPSPG  - surface pressure
!                             PSPSPDG - pressure departure columns (NHS)
!                             PSPSVDG - pseudo-vertical divergence columns (NHS)
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPQ     - distributed humidity
!                             PPSP    - distributed surface pressure
!                             PPSPD   - distributed pressure departure
!                             PPSVD   - distributed pseudo-vertical divergence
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
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVL   ,LGPQ
      USE YOMCT0   , ONLY : NPRTRN   ,LNHDYN
      USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,
     &            NUMLL    ,NPTRLL   ,
     &            MYSENDN  ,MYRECVV  ,MYSENDSETN,MYRECVSETV,
     &            MYSETV   ,MYSETN   ,
     &            NPSURF   ,NPSP     ,NSPEC2V
      USE YOMTAG   , ONLY : MTAGSM
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN) :: PSPVORG(:,:), PSPDIVG(:,:)
      REAL,INTENT(IN) :: PSPTG  (:,:), PSPQG  (:,:)
      REAL,INTENT(IN) :: PSPSPG (:)
      REAL,INTENT(IN) :: PSPSPDG(:,:),PSPSVDG(:,:)

      REAL,INTENT(OUT) :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(OUT) :: PPT  (:,:),PPQ  (:,:)
      REAL,INTENT(OUT) :: PPSP (:)
      REAL,INTENT(OUT) :: PPSPD(:,:),PPSVD(:,:)
      END SUBROUTINE ETRSTOM
