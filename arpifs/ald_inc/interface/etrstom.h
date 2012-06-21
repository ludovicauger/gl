      SUBROUTINE ETRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                   PSPSPDG,PSPSVDG,
     &                   PPVOR,PPDIV,PPT,PPQ,PPSP,PPSPD,PPSVD,KBUFLEN)
!
!**** *etrstom * - transposition from vertical to horizontal spectral
!                 coefficients
!
!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.
!
!
!**   Interface.
!     ----------
!        *call* *etrstom
!
!        Explicit arguments : PSPDIVG -
!        -------------------- PSPTG   - 
!                             PSPSPG  - 
!                             PSPSPDG -
!                             PSPSVDG -
!                             PPDIV   -
!                             PPT     -
!                             PPSP    -
!                             PPSPD   -
!                             PPSVD   -
!
!        Implicit arguments :
!        --------------------
!
!     Method.
!     -------
!        See documentation
!
!     Externals.
!     ----------
!
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        MPP Group *METEO-FRANCE*
!
!     Modifications.
!     --------------
!        Original: 96-05-17 
!     ------------------------------------------------------------------
!
      REAL,INTENT(IN) :: PSPVORG(:,:), PSPDIVG(:,:)
      REAL,INTENT(IN) :: PSPTG  (:,:), PSPQG  (:,:)
      REAL,INTENT(IN) :: PSPSPG (:)
      REAL,INTENT(IN) :: PSPSPDG(:,:),PSPSVDG(:,:)
!
      REAL,INTENT(OUT) :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(OUT) :: PPT  (:,:),PPQ  (:,:)
      REAL,INTENT(OUT) :: PPSP (:)
      REAL,INTENT(OUT) :: PPSPD(:,:),PPSVD(:,:)
!
      END SUBROUTINE ETRSTOM
