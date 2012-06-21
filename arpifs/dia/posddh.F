      SUBROUTINE POSDDH
!****
!     ------------------------------------------------------------------

!     GESTION DES SORTIES
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     BUT
!     ---
!      EN FONCTION DES INDICATEURS LOGIQUES PERMANENTS ET CEUX
!     DU MOMENT (LHDOUFG,LHDOUFZ,LHDOUFD,LHDOUP) REALISE DES SYNTHESES
!     DES DIAGNOSTICS DES DOMAINES INTERNES PAR PROCESSEUR EN DIAGNOSTICS
!     SUR DES DOMAINES DE L USAGER. LES RESULTATS SONT ENSUITE IMPRIMES
!     ET/OU TRANSCRITS SUR UN FICHIER

!     ARGUMENTS D ENTREE
!     ------------------

!     ARGUMENTS IMPLICITES
!     --------------------
!       UNITE NULOUT
!       INDICATEURS LOGIQUES, COMMON /YOMLDDH/
!       EN PARTICULIER LHDOUP ET LHDOUFG,LHDOUFZ,LHDOUFD GERES PAR CNT4
!                      ------    ------
!         DANS LE COMDECK * YOMMDDH * POUR LES MASQUES
!       DIMENSIONS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /DDHDIM/
!       ET DIMENSIONS POUR LES TABLEAUX DE CUMULS
!       POINTEURS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /POMMDDH/
!       DECLARATION DES MASQUES ET LEURS AUXILLIAIRES
!       NSTEP ET D AUTRES PARAMETRES COMME AUXILLIAIRES EVANTUELS
!       NINDAT, NSSSSS (YOMRIP), CFNDDH, LINC (YOMOP),
!       NPODDH (YOMLUN)

!     AUTRES ENTREES
!     --------------
!       SOUS PROGRAMMES UTILISES
!        SYNTHESE POUR UN DOMAINE DE L UTILISATEUR   PPSYDH
!        IMPRESSION D UN BILAN                       PPEDDH
!        OUVERTURE DE FICHIER
!        ECRITURE D UN FICHIER                       PPFIDH
!        FERMETURE DE FICHIER

!      QUELQUES PARAMETRES NOTABLES
!      ----------------------------
!        ILONDO : NOMBRE D ARTICLES PROPRES A UN DOMAINE
!        ILDOC : LONGUEUR DE L ARTICLE DOCUMENTAIRE FICHIER

!     SORTIES
!     -------
!        PAS DE SORTIES DIRECTES: GERE LES APPELS AUX SS-PRGM

!     ORIGINAL
!     --------
!     91-03-04, Alain Joly.

!     MODIFICATIONS
!     -------------
!     92-10-05, J.M. Piriou: liste des articles ecrits (CALL LFILAF).
!     97-06-16, P. Viterbo : new style for surface DDH.


!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMLUN   , ONLY : NULOUT   ,NPODDH
      USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMOP    , ONLY : CFNDDH   ,LINC
      USE YOMLDDH  , ONLY : LHDGLB   ,LHDZON   ,LHDDOP   ,LHDLFI   ,
     &            LHDHKS   ,LHDMCI   ,LHDENT   ,LHDPRG   ,LHDPRZ   ,
     &            LHDPRD   ,LHDEFG   ,LHDEFZ   ,LHDEFD   ,LHDLIST  ,
     &            LHDVRF   ,LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,LHDOUP   ,
     &            LHDFIL
      USE YOMMDDH  , ONLY : NDHKD    ,NDHNOM   ,NDHIDH   ,NDHCS    ,
     &            NDHCV    ,NDHCVSU  ,NDHCSSU  ,NDHVV    ,NDHFVD   ,
     &            NDHFVP   ,NDHVS    ,NDHFSD   ,NDHFSP   ,NDHFFS   ,
     &            NDHVFS   ,NDHZPR   ,FNODDH   ,HDSFGL   ,NLRDDH   ,
     &            NURDDH   ,NLXDDH   ,NUXDDH   ,HDSFLA   ,HDSFDU
      USE YOMPGO   , ONLY : NLENRBL2
      USE YOMPADDH , ONLY : NGPUMASK
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
      REAL ZDDHCV (0:NFLEVG,NDHCVSU+NDHVV)
      REAL ZDDHCS (NDHCSSU+NDHVS)
      REAL ZDHNOM(11)
      INTEGER IGRDDH(NDHIDH)
      INTEGER IDATEF(11), IDOCFI(17)
      CHARACTER CLRAC*3, CLGLB*2, CLZON*2, CLDOM*2
      CHARACTER CLNAMX*4, CLNMFI*14
      INTEGER ILDOC, INIMES, INBARP, INBARI, ILONDO, ICOREP
      CHARACTER CLSTOP*10, CLSTCL*10, CLNOMA*16
      LOGICAL LLNOMM, LLERFA, LLIMST


!     SORTIE EXPRESS AU PREMIER PAS DE TEMPS
      IF ( NSTEP.LE.0 ) RETURN

!     RACINES DE NOMS
      CLGLB = 'GL'
      CLZON = 'ZO'
      CLDOM = 'DL'
!     LONGUEUR DE L ARTICLE DOCUMENTAIRE
      ILDOC = 17
!     OPTIONS POUR LOGICIEL LFI
      CLSTOP = 'NEW'
      CLSTCL = 'KEEP'
      LLERFA = .TRUE.
      LLIMST = .FALSE.
      INIMES = 1
      IF ( LHDLIST ) THEN
        LLIMST = .TRUE.
        INIMES = 2
      ENDIF
      INBARP = 0
      INBARI = 0
      ICOREP = 0
      LLNOMM = .TRUE.

      ILONSOL = 0
      IF ( NDHVS.NE.0 ) ILONSOL = ILONSOL + 2
      IF ( (NDHCS-NDHVS).NE.0 ) ILONSOL = ILONSOL + 1
      IF ( (NDHVFS).NE.0 ) ILONSOL = ILONSOL + 1
      IF ( (NDHFFS).NE.0 ) ILONSOL = ILONSOL + 1

      ILONDO = 1 + NDHCV + NDHVV + ILONSOL
!*
!     ------------------------------------------------------------------
!     1.- SYNTHESE LOGIQUE : QUE DOIT-ON FAIRE ?
!     DOMAINE GLOBAL
      LLPOGL = LHDGLB .AND. ((LHDPRG.AND.LHDOUP) .OR.
     & (LHDEFG.AND.LHDOUFG))
!     BANDES ZONALES
      LLPOZOF = LHDZON .AND. (LHDEFZ.AND.LHDOUFZ)
      LLPOZOP = LHDZON .AND. (LHDPRZ.AND.LHDOUP)
!     DOMAINES LIMITES
      LLPODO = LHDDOP .AND. ((LHDPRD.AND.LHDOUP) .OR.
     & (LHDEFD.AND.LHDOUFD))
      LLPODOF = LHDDOP .AND. (LHDEFD.AND.LHDOUFD)

      IF (NPRINTLEV.GE.1) THEN
        WRITE (NULOUT,*) ' ' 
        WRITE (NULOUT,*) ' DDH * POSDDH - GESTION SORTIES * ',
     &   ' NSTEP = ',NSTEP
      ENDIF
      IF ( LHDLIST ) THEN
        WRITE (NULOUT,*) ' DDH * LLPOGL = ',LLPOGL
        WRITE (NULOUT,*) ' DDH * LLPOZOF = ',LLPOZOF,
     &   ' LLPOZOP = ',LLPOZOP
        WRITE (NULOUT,*) ' DDH * LLPODO = ',LLPODO,
     &   ' LLPODOF = ',LLPODOF
        WRITE (NULOUT,*) ' DDH * ILONDO = ',ILONDO,
     &   ' DONT ILONSOL = ',ILONSOL
      ENDIF
!*
!     1.1- PREPARATIONS POUR LES IDENTIFICATIONS
      CLRAC = CFNDDH(1:3)
      CLNAMX = CFNDDH(6:9)
      IF ( LINC ) THEN
        IINC = NINT( REAL(NSTEP)*TSTEP/3600. )
      ELSE
        IINC = NSTEP
      ENDIF
      WRITE (CLNMFI,'(A3,''XX'',A4,''+'',I4.4)') CLRAC, CLNAMX,
     & IINC

      IF (NPRINTLEV.GE.1) THEN
        WRITE (NULOUT,*) ' DDH * POS NOM GENERIQUE FICHIERS ',
     &   CLNMFI
      ENDIF

!     TABLEAU DE DATE
      ZSEC=REAL(NSTEP)*TSTEP
      ISEC=NINT(ZSEC)

!     ANNEE
      IDATEF(1) = NINDAT / 10000
!     MOIS
      IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!     JOUR DU MOIS
      IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!    HEURE DU JOUR
      IDATEF(4) = NSSSSS / 3600
!    MINUTES
      IDATEF(5) = 0

      ISEC=ISEC/3600
      IF (ISEC.LE.0) THEN
!     ANALYSE INITIALISEE
        IDATEF(6) = 1
        IDATEF(7) = 0
        IDATEF(8) = 0
        IDATEF(9) = 1
      ELSE
!     PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
        IF ( ISEC.LT.65000 ) THEN
          IDATEF(6) = 1
          IDATEF(7) = ISEC
        ELSE
          IDATEF(6) = 2
          IDATEF(7) = ISEC/24
        ENDIF
        IDATEF(8) = 0
        IDATEF(9) = 10
      ENDIF
      IDATEF(10) = NSTEP
      IDATEF(11) = 0

!     TABLEAU DE DOCUMENTATION DE FICHIER
      DO JDOC = 1, ILDOC
        IDOCFI(JDOC) = 0
      ENDDO
      IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD) THEN
        IF ( LHDHKS ) IDOCFI(2) = 1
        IF ( LHDMCI ) IDOCFI(3) = 1
        IF ( LHDENT ) IDOCFI(4) = 1
        IDOCFI(5) = NSTEP
        IDOCFI(6) = NFLEVG
        IDOCFI(7) = NDHCV
        IDOCFI(8) = NDHCS
        IDOCFI(9) = NDHVV
        IDOCFI(10) = NDHFVD
        IDOCFI(11) = NDHFVP
        IDOCFI(12) = NDHVS
        IDOCFI(13) = NDHFSD
        IDOCFI(14) = NDHFSP
        IDOCFI(16) = NDHVFS
        IDOCFI(17) = NDHFFS
      ENDIF
!*
!     ------------------------------------------------------------------
!     2.- TRAITEMENT DU GLOBE
      IF ( LLPOGL ) THEN
!     INITIALISE LE TABLEAU DE DISTRIBUTION
        DO JDHI = 1, NDHIDH
          IGRDDH(JDHI) = JDHI
        ENDDO

!     INITIALISE LE TABLEAU D IDENTIFICATION
        DO JID = 1, 10
          ZDHNOM(JID) = 0.
        ENDDO
        ZDHNOM(11) = 5.

!     CONSTITUTION DES MOYENNES GLOBALES
        ITID=0
        IMASK=0
        CALL PPSYDH (IGRDDH,NDHIDH,HDSFGL,ZDDHCV,ZDDHCS,
     &   ITID,IMASK)

!fw
!fw      !!!!!!!!!!!   kann doch in ppsydh gemacht werden
!fw
!fw       if not master send HDSFGL,ZDDHCV,ZDDHCS to master
!fw       if master recv
!fw       if master assemble global result
!fw
!fw       if master do the printing and i/o
!fw
!     IMPRESSION EVENTUELLE DU BILAN EN MOYENNE VERTICALE
        IF(MYPROC.EQ.1) THEN
          IF ( LHDPRG.AND.LHDOUP) THEN
            CALL PPEDDH (ZDHNOM,ZDDHCV,ZDDHCS,CLNAMX,IDATEF)
          ENDIF

!     SORTIE EVENTUELLE SUR UN FICHIER RESERVE
          IF ( LHDEFG.AND.LHDOUFG ) THEN
!     OUVERTURE FICHIER
            CLNMFI(4:5) = CLGLB
            IDOCFI(1) = 5
            IDOCFI(15) = 1
            INBARP = 3 + ILONDO
            INBARPE=(5+ILONDO)*2
            IF(LHDLFI) THEN
              CALL LFIOUV
     &         (ICOREP,NPODDH,LLNOMM,CLNMFI,CLSTOP,
     &         LLERFA,LLIMST,INIMES,INBARP,INBARI)
              WRITE (NULOUT,*) ' DDH * POS LFI ICOREP = ',ICOREP,
     &         ' INBARI = ',INBARI,' NOM = ',CLNMFI
            ELSE
              CALL INIPGO(1,INBARPE)
            ENDIF
            IVIDE = 0
!     NOM DE L EXPERIENCE
            IF(LHDLFI) THEN
!fw   lfiecr = dummy routine
              CALL LFIINTECR (ICOREP,NPODDH,CLNAMX,IVIDE,1)
            ELSE
              CALL ADDPGRI(CLNAMX,1,IVIDE,1)
            ENDIF
!     ARTICLE DATE
            IF(LHDLFI) THEN
              CALL LFIINTECR (ICOREP,NPODDH,'DATE',IDATEF,11)
            ELSE
              CALL ADDPGRI('DATE',1,IDATEF,11)
            ENDIF
!     ARTICLE DOCUMENTAIRE
            IF(LHDLFI) THEN
              CALL LFIINTECR (ICOREP,NPODDH,'DOCFICHIER',IDOCFI,ILDOC)
            ELSE
              CALL ADDPGRI('DOCFICHIER',1,IDOCFI,ILDOC)
            ENDIF
!     ARTICLE ECHEANCE
            IF(LHDLFI) THEN
              CALL LFIECR (ICOREP,NPODDH,'ECHEANCE',ZSEC,1)
            ELSE
              CALL ADDPGR('ECHEANCE',1,ZSEC,1)
            ENDIF
!     ARTICLES SCIENTIFIQUES
            INUM = 1
            CALL PPFIDH (ZDHNOM,ZDDHCV,ZDDHCS,INUM)
!     LISTE DES ARTICLES ECRITS
            IF (LHDFIL) CALL LFILAF ( ICOREP,NPODDH,.FALSE. )
!     FERMETURE FICHIER
            IF(LHDLFI) THEN
              CALL LFIFER (ICOREP,NPODDH,CLSTCL)
            ELSE
              CALL ADDPGRI('BLOCKLENGTH',1,NLENRBL2,1)
              CALL WRPGR(CLNMFI,IDATEF(1),IDATEF(2),IDATEF(3),
     &         IDATEF(4),IDATEF(5),NSTEP)
            ENDIF
          ENDIF
        ENDIF
      ENDIF
!*
!     ------------------------------------------------------------------
!     3.- TRAITEMENT DES BANDES ZONALES
      IF ( LLPOZOP .AND. (.NOT.LLPOZOF) ) THEN
!     IMPRIME LA BANDE DE LATITUDE NDHZPR
!     IDENTIFICATION
        DO JID = 1, 10
          ZDHNOM(JID) = 0.
        ENDDO
        ZDHNOM(2) = REAL(NDHZPR)
        ZDHNOM(3) = REAL(NDHKD)
        ZDHNOM(4) = 1. - 2.*(ZDHNOM(2)-0.5)/ZDHNOM(3)
        ZDHNOM(11) = 6.

!     CONSTITUTION DES MOYENNES SUR UNE BANDE ZONALE
        ITID=NDHZPR
        IMASK=0
        CALL PPSYDH (NLRDDH(1,NDHZPR),NLXDDH(NDHZPR),
     &   HDSFLA(NDHZPR),ZDDHCV,ZDDHCS,ITID,IMASK)

!     IMPRESSION DU BILAN EN MOYENNE VERTICALE

        IF(MYPROC.EQ.1) THEN
          CALL PPEDDH (ZDHNOM,ZDDHCV,ZDDHCS,CLNAMX,IDATEF)
        ENDIF

      ENDIF

      IF ( LLPOZOF ) THEN
!fw
!fw      only master does file i/o
!fw
!     SORTIE D UN FICHIER REGROUPANT L ENSEMBLE DES BANDES DE LATITUDE

!     OUVERTURE FICHIER

        IF(MYPROC.EQ.1) THEN
          CLNMFI(4:5) = CLZON
          IDOCFI(1) = 6
          IDOCFI(15) = NDHKD
          INBARP = 3 + NDHKD*ILONDO
          INBARPE=(5+ILONDO)*2
          IF(LHDLFI) THEN
            CALL LFIOUV
     &       (ICOREP,NPODDH,LLNOMM,CLNMFI,CLSTOP,
     &       LLERFA,LLIMST,INIMES,INBARP,INBARI)
            WRITE (NULOUT,*) ' DDH * POS LFI ICOREP = ',ICOREP,
     &       ' INBARI = ',INBARI,' NOM = ',CLNMFI
          ELSE
            CALL INIPGO(NDHKD,INBARPE)
          ENDIF
          IVIDE = 0
!     NOM DE L EXPERIENCE
          IF(LHDLFI) THEN
            CALL LFIINTECR (ICOREP,NPODDH,CLNAMX,IVIDE,1)
          ELSE
            CALL ADDPGRI(CLNAMX,1,IVIDE,1)
          ENDIF
!     ARTICLE DATE
          IF(LHDLFI) THEN
            CALL LFIINTECR (ICOREP,NPODDH,'DATE',IDATEF,11)
          ELSE
            CALL ADDPGRI('DATE',1,IDATEF,11)
          ENDIF
!     ARTICLE DOCUMENTAIRE
          IF(LHDLFI) THEN
            CALL LFIINTECR (ICOREP,NPODDH,'DOCFICHIER',IDOCFI,ILDOC)
          ELSE
            CALL ADDPGRI('DOCFICHIER',1,IDOCFI,ILDOC)
          ENDIF
!     ARTICLE ECHEANCE
          IF(LHDLFI) THEN
            CALL LFIECR (ICOREP,NPODDH,'ECHEANCE',ZSEC,1)
          ELSE
            CALL ADDPGR('ECHEANCE',1,ZSEC,1)
          ENDIF

        ENDIF

        DO JKD = 1, NDHKD
!     IDENTIFICATION
          DO JID = 1, 10
            ZDHNOM(JID) = 0.
          ENDDO
          ZDHNOM(2) = REAL(JKD)
          ZDHNOM(3) = REAL(NDHKD)
          ZDHNOM(4) = 1. - 2.*(ZDHNOM(2)-0.5)/ZDHNOM(3)
          ZDHNOM(11) = 6.

!     CONSTITUTION DES MOYENNES SUR LA BANDE ZONALE COURANTE

          ITID=JKD
          IMASK=0
          CALL PPSYDH (NLRDDH(1,JKD),NLXDDH(JKD),HDSFLA(JKD),
     &     ZDDHCV,ZDDHCS,ITID,IMASK)

!fw
!fw      !!!!!!!!!!!   kann doch in ppsydh gemacht werden
!fw
!fw          if not master send HDSFLA(JKD),ZDDHCV,ZDDHCS
!fw          if master recv
!fw
!fw          if master assemble results
!fw          if master print
!fw
!     IMPRESSION EVENTUELLE
          IF(MYPROC.EQ.1) THEN
            IF (LLPOZOP.AND.(JKD.EQ.NDHZPR)) THEN
              CALL PPEDDH (ZDHNOM,ZDDHCV,ZDDHCS,CLNAMX,IDATEF)
            ENDIF

!     ECRITURE DE LA BANDE ZONALE SUR FICHIER
            INUM = JKD
            CALL PPFIDH (ZDHNOM,ZDDHCV,ZDDHCS,INUM)
!     LISTE DES ARTICLES ECRITS
            IF (LHDFIL) CALL LFILAF ( ICOREP,NPODDH,.FALSE. )
          ENDIF

        ENDDO

!     FERMETURE DU FICHIER

        IF(MYPROC.EQ.1) THEN
!fw
          IF(LHDLFI) THEN
            CALL LFIFER (ICOREP,NPODDH,CLSTCL)
          ELSE
            CALL ADDPGRI('BLOCKLENGTH',1,NLENRBL2,1)
            CALL WRPGR(CLNMFI,IDATEF(1),IDATEF(2),IDATEF(3),
     &       IDATEF(4),IDATEF(5),NSTEP)
          ENDIF
        ENDIF
      ENDIF
!*
!     ------------------------------------------------------------------
!     4.- TRAITEMENT DES DOMAINES DE L UTILISATEUR
      IF ( LLPODO ) THEN
        IF ( LLPODOF ) THEN
!fw
!fw      if master do file i/o
!fw
          IF(MYPROC.EQ.1) THEN
!fw
!     OUVERTURE FICHIER
            CLNMFI(4:5) = CLDOM
            IDOCFI(1) = 1
            IDOCFI(15) = NDHNOM
            INBARP = 3 + NDHNOM*ILONDO
            INBARPE=(5+ILONDO)*2
            IF(LHDLFI) THEN
              CALL LFIOUV
     &         (ICOREP,NPODDH,LLNOMM,CLNMFI,CLSTOP,
     &         LLERFA,LLIMST,INIMES,INBARP,INBARI)
              WRITE (NULOUT,*) ' DDH * POS LFI ICOREP = ',ICOREP,
     &         ' INBARI = ',INBARI,' NOM = ',CLNMFI
            ELSE
              CALL INIPGO(NDHNOM,INBARPE)
            ENDIF
            IVIDE = 0
!     NOM DE L EXPERIENCE
            IF(LHDLFI) THEN
              CALL LFIINTECR (ICOREP,NPODDH,CLNAMX,IVIDE,1)
            ELSE
              CALL ADDPGRI(CLNAMX,1,IVIDE,1)
            ENDIF
!     ARTICLE DATE
            IF(LHDLFI) THEN
              CALL LFIINTECR (ICOREP,NPODDH,'DATE',IDATEF,11)
            ELSE
              CALL ADDPGRI('DATE',1,IDATEF,11)
            ENDIF
!     ARTICLE DOCUMENTAIRE
            IF(LHDLFI) THEN
              CALL LFIINTECR (ICOREP,NPODDH,'DOCFICHIER',IDOCFI,ILDOC)
            ELSE
              CALL ADDPGRI('DOCFICHIER',1,IDOCFI,ILDOC)
            ENDIF
!     ARTICLE ECHEANCE
            IF(LHDLFI) THEN
              CALL LFIECR (ICOREP,NPODDH,'ECHEANCE',ZSEC,1)
            ELSE
              CALL ADDPGR('ECHEANCE',1,ZSEC,1)
            ENDIF
          ENDIF
        ENDIF


        DO JBOX = 1, NDHNOM
!     RECHERCHE L IDENTIFICATION DU DOMAINE
          IMASK = NINT( FNODDH(1,JBOX) )
          IDOM = NINT( FNODDH(2,JBOX) )

          IF (NPRINTLEV.GE.1) THEN
            WRITE (NULOUT,*) ' DDH * DOMAINE (',IMASK,',',IDOM,') = ',
     &       JBOX,' EN SORTIE '
          ENDIF

!     CONSTITUTION DES MOYENNES SUR LE DOMAINE
          ITID=-1
          IF( LMESSP )THEN
            ICOMM=0
            DO JROC=1,NPROC
              IF( NGPUMASK(JBOX,JROC).EQ.1 )THEN
                ICOMM=ICOMM+1
              ENDIF
            ENDDO
            IF( ICOMM.EQ.0 )THEN
              WRITE(NULOUT,'("POSDDH:  DOMAIN CONTAINS NO POINTS")')
              GOTO 400
            ENDIF
          ENDIF
          CALL PPSYDH (NURDDH(1,IDOM,IMASK),NUXDDH(IDOM,IMASK),
     &     HDSFDU(IDOM,IMASK),ZDDHCV,ZDDHCS,ITID,JBOX)

!fw
!fw       if master assemble results
!fw       if master print
!fw
!     IMPRESSION EVENTUELLE DU BILAN VERTICAL
          IF(MYPROC.EQ.1) THEN
            IF ( LHDPRD.AND.LHDOUP )
     &       THEN
              CALL PPEDDH (FNODDH(1,JBOX),ZDDHCV,ZDDHCS,
     &         CLNAMX,IDATEF)
            ENDIF

!     TRANSFERT DE CE DOMAINE SUR LE FICHIER
            IF ( LLPODOF ) THEN
              INUM = JBOX
              CALL PPFIDH (FNODDH(1,JBOX),ZDDHCV,ZDDHCS,INUM)
!          LISTE DES ARTICLES ECRITS
              IF (LHDFIL) CALL LFILAF ( ICOREP,NPODDH,.FALSE. )
            ENDIF

          ENDIF
  400     continue
        ENDDO

        IF ( LLPODOF ) THEN
!     FERMETURE FICHIER
          IF(MYPROC.EQ.1) THEN
            IF(LHDLFI) THEN
              CALL LFIFER (ICOREP,NPODDH,CLSTCL)
            ELSE
              CALL ADDPGRI('BLOCKLENGTH',1,NLENRBL2,1)
              CALL WRPGR(CLNMFI,IDATEF(1),IDATEF(2),IDATEF(3),
     &         IDATEF(4),IDATEF(5),NSTEP)
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*
!     ------------------------------------------------------------------
!     5.- EDITION SOUS L OPTION DE CONTROLE/MAINTENANCE
      IF ( LHDVRF .AND. LHDOUP ) THEN
        CALL PPVFDH
      ENDIF

      IF (NPRINTLEV.GE.1) THEN
        WRITE (NULOUT,*) ' POSDDH * FINI '
      ENDIF
      RETURN
      END SUBROUTINE POSDDH
