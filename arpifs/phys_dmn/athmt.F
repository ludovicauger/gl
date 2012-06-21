!-----------------------------------------------------------------------
      SUBROUTINE ATHMT ( KERR )
!-----------------------------------------------------------------------

!**** *ATHMT* - CONTROLE DE L'INITIALISATION DES VARIABLES D'ACHMT.

!     Sujet.
!     ------
!       - VERIFICATION DE L'INITIALISATION DES ENTREES NECESSAIRES
!             AU BON DEROULEMENT DES CALCULS DE LA ROUTINE ACHMT
!             ( FLAGS  Nxxxxxx  POSITIONNES A UN ? ).
!         INITIALISATION A 1 DES FLAGS  Nxxxxxx CORRESPONDANT
!             AUX SORTIES DE LA ROUTINE ACHMT.
!       - INITIALIZATION CONTROL OF ACHMT INPUT VARIABLES
!             ( Nxxxxxx INPUT FLAGS SET TO ONE ? ).
!         SET UP TO 1 OF Nxxxxxx FLAGS ASSOCIATED WITH
!             ACHMT OUTPUT VARIABLES.

!**   Interface.
!     ----------
!        *CALL* *ATHMT (KERR)*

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
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LNEIGE   ,LSNV     ,LSOLV
      USE PHYFLAG  , ONLY : NCP      ,NCPS     ,NDPHIT   ,NDPHIV   ,
     &            NPHI     ,NPHIF    ,NPRS     ,NPRSF    ,NQ       ,
     &            NQCLS    ,NQS      ,NR       ,NRHCLS   ,NRS      ,
     &            NT       ,NTCLS    ,NU       ,NUCLS    ,NV       ,
     &            NVCLS
      USE PHYFLGM  , ONLY : NCD      ,NCDN     ,NCDROV   ,NCH      ,
     &            NCHROV   ,NDQSTS   ,NGWDCS   ,NGZZ     ,NGZ0     ,
     &            NGZ0F    ,NGZ0H    ,NHQ      ,NHU      ,NHV      ,
     &            NITM     ,NNBVNOB  ,NNEIJ    ,NNEIJG   ,NNEIJV   ,
     &            NQSATS   ,NSNS     ,NSTAB    ,NTS      ,NVEG0    ,
     &            NVEGS    ,NWFC     ,NWS

      IMPLICIT LOGICAL (L)


      KERR=1

      IF (LNEIGE) THEN
        IF ( NSNS.EQ.0 ) RETURN
      ENDIF

      IF ( NGZ0F.EQ.0 ) RETURN
      IF ( NTS.EQ.0 ) RETURN
      IF ( NPRS.EQ.0 ) RETURN
      IF ( NITM.EQ.0 ) RETURN

      IF (LSOLV) THEN
        IF ( NHV.EQ.0 ) RETURN
        IF ( NWFC.EQ.0 ) RETURN
        IF ( NGZ0H.EQ.0 ) RETURN
      ENDIF

      IF (LSNV) THEN
        IF ( NNEIJG.EQ.0 ) RETURN
        IF ( NNEIJV.EQ.0 ) RETURN
      ENDIF

      IF ( NWS.EQ.0 ) RETURN
      IF ( NVEG0.EQ.0 ) RETURN
      IF ( NQ.EQ.0 ) RETURN
      IF ( NPHIF.EQ.0 ) RETURN
      IF ( NPHI.EQ.0 ) RETURN
      IF ( NU.EQ.0 ) RETURN
      IF ( NV.EQ.0 ) RETURN
      IF ( NR.EQ.0 ) RETURN
      IF ( NT.EQ.0 ) RETURN
      IF ( NCP.EQ.0 ) RETURN

      NNEIJ=1
      NGZ0=1

      IF (LSOLV) THEN
        NGZZ=1
      ENDIF

      NQSATS=1
      NDQSTS=1
      NHU=1

      IF (.NOT.LSOLV) THEN
        NHQ=1
      ENDIF

      NQS=1
      NCPS=1
      NRS=1
      NCDN=1
      NSTAB=1
      NCD=1
      NCDROV=1
      NCH=1
      NCHROV=1
      NNBVNOB=1
      NGWDCS=1

      IF ( NDPHIT.EQ.0 ) RETURN
      IF ( NDPHIV.EQ.0 ) RETURN

      NQCLS=1
      NTCLS=1
      NUCLS=1
      NVCLS=1
      NVEGS=1

      IF ( NPRSF.EQ.0 ) RETURN
      NRHCLS=1

      KERR=0
      RETURN
      END SUBROUTINE ATHMT
