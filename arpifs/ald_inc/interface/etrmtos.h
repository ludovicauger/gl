      SUBROUTINE ETRMTOS(PPVOR,PPDIV,PPT,PPQ,PPSP,PPSPD,PPSVD,
     &                   PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                   PSPSPDG,PSPSVDG,KBUFLEN)
!
!**** *etrmtos * - transposition from horizontal to vertical spectral
!                 coefficients
!
!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.
!
!
!**   Interface.
!     ----------
!        *call* *etrmtos
!
!        Explicit arguments : PPDIV   -
!        -------------------- PPT     -
!                             PPSP    -
!                             PSPDIVG -
!                             PSPTG   -
!                             PSPSPG  -
!                             PSPSPDG -
!                             PSPSVDG -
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
      REAL,INTENT(IN)  :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(IN)  :: PPT(:,:),PPQ(:,:),PPSP(:)
      REAL,INTENT(IN)  :: PPSPD(:,:),PPSVD(:,:)
      REAL,INTENT(OUT) :: PSPVORG(:,:),PSPDIVG (:,:)
      REAL,INTENT(OUT) :: PSPTG (:,:),PSPQG (:,:)
      REAL,INTENT(OUT) :: PSPSPG (:)
      REAL,INTENT(OUT) :: PSPSPDG(:,:),PSPSVDG(:,:)
!
      END SUBROUTINE ETRMTOS
