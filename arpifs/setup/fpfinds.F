      SUBROUTINE FPFINDS(KFLD,KLEV,KLVP,KSDO,KSDP,CDFIELD,
     &                   KGPP,KFPGT1,KFLDGT1,KLEVGT1,KSDOGT1,KSDPGT1,
     &                   KAUX,KFPAUXB,KFLDAUX,KLEVAUX,KSDOAUX,KSDPAUX)


      USE YOMDIM   , ONLY : NFPXLEV
      USE YOMFPC   , ONLY : NFPDOM

#ifdef DOC

!**** *FPFINDS*  - Computes Full Post-Processing descriptors of dynamics

!     PURPOSE.
!     --------
!        To initialise each working array to describe post-processed fields ; 
!        if the descriptor is positive, the field is will be spectrally fitted ; 
!        if it is not, the field will not be spectrally fitted.


!**   INTERFACE.
!     ----------
!       *CALL* *FPFINDS*

!        EXPLICIT ARGUMENTS
!        --------------------


!        IMPLICIT ARGUMENTS
!        --------------------
!           YOM4FPOS YOMVPOS YOMAFN

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-11-08
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*(*) CDFIELD
      INTEGER KFLDGT1(KFPGT1),KFLDAUX(KFPAUXB)
      INTEGER KLEVGT1(KFPGT1),KLEVAUX(KFPAUXB)
      INTEGER KSDOGT1(KFPGT1),KSDOAUX(KFPAUXB)
      INTEGER KSDPGT1(NFPDOM,KFPGT1),KSDPAUX(NFPDOM,KFPAUXB)
      INTEGER KLVP(NFPXLEV)
      INTEGER KSDO(NFPXLEV),KSDP(NFPDOM,NFPXLEV)


!*       1. INITIALIZE THE LIST OF FIELDS TO POST-PROCESS

      IF (KFLD.GT.0) THEN
        CALL SUFPDS(KFLD,KLEV,KLVP,KSDO,KSDP,CDFIELD,
     &   KGPP,KFPGT1,KFLDGT1,KLEVGT1,KSDOGT1,KSDPGT1)
      ELSEIF(KFLD.LT.0) THEN
        CALL SUFPDS(KFLD,KLEV,KLVP,KSDO,KSDP,CDFIELD,
     &   KAUX,KFPAUXB,KFLDAUX,KLEVAUX,KSDOAUX,KSDPAUX)
      ENDIF


      RETURN
      END SUBROUTINE FPFINDS
