!-----------------------------------------------------------------------
      SUBROUTINE ATSOL ( KERR )
!-----------------------------------------------------------------------

!**** *ATSOL* - CONTROLE DE L'INITIALISATION DES VARIABLES D'ACSOL.

!     Sujet.
!     ------
!       - VERIFICATION DE L'INITIALISATION DES ENTREES NECESSAIRES
!             AU BON DEROULEMENT DES CALCULS DE LA ROUTINE ACSOL
!             ( FLAGS  Nxxxxxx  POSITIONNES A UN ? ).
!         INITIALISATION A 1 DES FLAGS  Nxxxxxx CORRESPONDANT
!             AUX SORTIES DE LA ROUTINE ACCLS.
!       - INITIALIZATION CONTROL OF ACCLS INPUT VARIABLES
!             ( Nxxxxxx INPUT FLAGS SET TO ONE ? ).
!         SET UP TO 1 OF Nxxxxxx FLAGS ASSOCIATED WITH
!             ACCLS OUTPUT VARIABLES.

!**   Interface.
!     ----------
!        *CALL* *ATSOL (KERR)*

!-----------------------------------------------------------------------

! -   ARGUMENTS DE SORTIE.
!     --------------------

!     KERR : INDICATEUR BINAIRE DE VARIABLE NON INITIALISEE.
!            ( PROBLEME SI KERR=1 ...)
!            BINARY INDICATOR OF UNINITIALIZED VARIABLE.
!            ( PROBLEM IF KERR=1 ...)

!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/PHYFLAG/
! COMMON/PHYFLGM/

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-12, J. Noilhan.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LSNV
      USE PHYFLGM  , ONLY : NARG     ,NCG      ,NCN      ,NCT      ,
     &            NC1      ,NC2      ,NC3      ,ND2      ,NGETRL   ,
     &            NGZ0F    ,NGZ0RLF  ,NITM     ,NIVEG    ,NNEIJG   ,
     &            NNEIJV   ,NRHONS   ,NSAB     ,NSNS     ,NVEG0    ,
     &            NWFC     ,NWP      ,NWPMX    ,NWS      ,NWSEQ    ,
     &            NWSMX    ,NWWILT

      IMPLICIT LOGICAL (L)


      IF ( LSNV ) THEN
        IF ( NGETRL.EQ.0 ) RETURN
        IF ( NGZ0F.EQ.0 ) RETURN
        IF ( NGZ0RLF.EQ.0 ) RETURN
        IF ( NRHONS.EQ.0 ) RETURN
        IF ( NSNS.EQ.0 ) RETURN
      ENDIF

      IF ( NARG.EQ.0 ) RETURN
      IF ( ND2.EQ.0 ) RETURN
      IF ( NITM.EQ.0 ) RETURN
      IF ( NIVEG.EQ.0 ) RETURN
      IF ( NSAB.EQ.0 ) RETURN
      IF ( NVEG0.EQ.0 ) RETURN
      IF ( NWP.EQ.0 ) RETURN
      IF ( NWS.EQ.0 ) RETURN

      IF ( LSNV ) THEN
        NCN=1
        NNEIJG=1
        NNEIJV=1
      ENDIF

      NC1=1
      NC2=1
      NC3=1
      NCG=1
      NCT=1
      NWFC=1
      NWPMX=1
      NWSEQ=1
      NWSMX=1
      NWWILT=1

      KERR=0
      RETURN
      END SUBROUTINE ATSOL
