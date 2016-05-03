        PROGRAM PROGRID
!
! ***** PROGRAMME LISANT UN FICHIER ARPEGE/ALADIN ET ECRIVANT EN GRIB
!
!       BUT.
!      ------
!
!       CE PROGRAMME LIT UN FICHIER LFI ISSU DU TRAITEMENT FULL-POS
!                    ET LE TRANSFORME EN FICHIER GRIBE
!                    NECESSAIRE A L'ALIMENTATION DE LA BDAP/CRAY DIAPASON ...
!
!       METHODE.
!     ------------
!
!        LECTURE DU CADRE DU FICHIER FA , DE LA DATE
!        LECTURE SEQUENTIEL DES CHAMPS A EXTRAIRE DU FICHIER FA
!        PUIS ECRITURE DE CEUX-CI, AU FORMAT GRIB.
!
!      REMARQUE.
!    ----------------
!      Attention au DATA des domaines ,des coordonnees
!                        des modeles et des echeances !!!
!
!        SOUS-PROGRAMMES INTERNES.
!      ----------------------------
!
!        PRODOM,PROFAC,PROCOR2,PROECR,POCHEC
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!        lfilec,fanion,facile,faitou,lficas,lfilaf,lfinfo,lfifer,lfilas
!
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT    20/09/95
!
!
!        MODIFICATIONS.
!        --------------
!                  JMA fevrier 96
!                  JMA jan 98
!                  JMA  nov 98
!                  JMA  fev 99
!                  JMA  sep 99
!                  JMA  jan 01
!                  JMA  aout 02
!                  JMA  oct  02
!                  JMA  nov 05
!                  JMA  jan 06
!------------------------------------------------------------------
!
        USE XRD_GETOPTIONS
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA
        INTEGER(KIND=JPIM),PARAMETER  :: JPINTLEN=8
!                         Nb de fichiers fullpos pouvant etre lus arbitraire
        INTEGER(KIND=JPIM),PARAMETER  :: JPMAX=20

!                        fichier de directive
!
        INTEGER(KIND=JPIM) :: ILEC=97
        INTEGER(KIND=JPIM) :: INUMOD
        INTEGER(KIND=JPIM) :: ISCI
        INTEGER(KIND=JPIM) :: ISCIZ
        INTEGER(KIND=JPIM) :: IHCTPI
        CHARACTER (LEN=4) :: CAT
        CHARACTER (LEN=5) :: CATS
        CHARACTER (LEN=5) :: CATZ
        CHARACTER (LEN=5) :: CDEC
!         decalage pour prevision CTPINI
        CHARACTER (LEN=7) :: CBAVAR
        CHARACTER (LEN=3) :: CBAVE
        CHARACTER (LEN=6) :: COMPA
        CHARACTER (LEN=1) :: CHOPER
!     compression du compactage moyen (K) ou mini(C)
!                              ou MAX (X) ou MAX light (L)
        LOGICAL  :: LLBAVE
!
!                                Fichier d'entree
!
        INTEGER(KIND=JPIM) :: IUFD=11
        INTEGER(KIND=JPIM) :: INIMES=1
        INTEGER(KIND=JPIM) :: IBARP=1
        INTEGER(KIND=JPIM) :: IREP,IBARI,ILGA,IPOSEX
        INTEGER(KIND=JPIM) :: INBARI,INBARP
        INTEGER(KIND=JPIM) :: INLATI,INXLON,INIVER
        INTEGER(KIND=JPIM) :: JI,JJ
        REAL(KIND=JPRB) :: PLONW,PLATS,PLONE,PLATN
        INTEGER(KIND=JPIM) :: ICHAAL
        INTEGER(KIND=JPIM) :: ICHALU
        LOGICAL  ::  LLNOMM, LLERFA, LLIMST
        LOGICAL  ::  LLOUT
        LOGICAL  ::  LLEXIST,LLEXISTN
        REAL(KIND=JPRB),DIMENSION(18) ::  ZGEOM
        CHARACTER (LEN=16)   :: CADRE
!
        INTEGER(KIND=JPIM) :: KDATE(22)
!    Interface 64 bits avec l' auxilaire  :
        INTEGER(KIND=JPINTLEN) :: IDIM_64(5)
        INTEGER(KIND=JPINTLEN) :: IDATE_64(11)
!
!        Fichier de sortie
        INTEGER(KIND=JPIM) :: IULSOR,IREPON
        CHARACTER(LEN=128) ::  CLFSOR
        CHARACTER (LEN=1)  :: CLMSOR='w'
        CHARACTER(LEN=128) , DIMENSION(JPMAX) :: CLFSORT
!
        CHARACTER (LEN=12 )   :: CDOMT
!                          domaine
!       pour la namelist
        INTEGER(KIND=JPIM) :: IN
        INTEGER(KIND=JPIM) :: NBDOM
        CHARACTER  (LEN=128),DIMENSION(JPMAX) :: CDNOMF
        CHARACTER  (LEN=128) :: CDNOM
        INTEGER(KIND=JPIM)  :: IULNAM=4
        INTEGER(KIND=JPIM) :: ITUNIT ! Time unit : 1=hour, 13=1/4hour
      NAMELIST /NAML/INUMOD,LLBAVE,NBDOM,CDNOMF,
     & CLFSORT,CHOPER,ISCI,ISCIZ,IHCTPI, ITUNIT
!      namelist sur fort.4 ou doit se trouver la liste des fichiers ..
!
!
        INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
        INTEGER(KIND=JPIM),DIMENSION(22) :: KSEC2
!      parameter for GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
        INTEGER(KIND=JPIM) :: KFCC
!                 KFCC = KSEC4(2) for GRIB data section 4
!

!
        INTEGER(KIND=JPIM) :: KULOUT=6
!
!  
        REAL (KIND=JPRB), ALLOCATABLE :: ZMASK (:)
        LOGICAL :: LLMASK, LLFA, LLON360
        CHARACTER(LEN=128) :: CLFA
        CHARACTER(LEN=16), POINTER :: CLONLY (:) => NULL ()
        CHARACTER(LEN=16), POINTER :: CLSKIP (:) => NULL ()

!       0.0 INITIALISATION MODELE/GRIB et Bavard ou pas
!
!        IL faut initialiser le numero du modele au sens GRIB
!         plusieurs cas soit Operationnel soit double
!          Soit chaine d'assimilation soit prevision soit analyse
!        A la date du 6/10/95 :
!                     201 analyse operationnelle
!                     211 prevision  operationnelle
!                     12  assimilation operationnelle
!                     202 analyse arpege double
!                     212 prevision double
!                     22  assimilation double
!       A la date du 22/11/95
!                     255 climatologie de surface
!
!       A la date du 20/02/96
!                     177 aladin France
!
!       En septembre 99
!                      75 previ saisonniere
!       en janvier 01
!                101 à 131 reserve pour la previ saisonniere
!                mais pour un centre emetteur 84
!
!       en octobre 2002
!                  211 pour prevision cutt-off court et 12 pour assimilation
!                  pour la prevision PEACE et numero de sous centre 100 a 110
!             Valeur par defaut  parametre d entree
!
        LLBAVE=.FALSE.
        INUMOD=-999
        ISCI=85
        ISCIZ=0
        IHCTPI=0
        CHOPER='K'
! nombre de domaine
        NBDOM=1
! par defaut nom des fichiers domaines etc...
        CDNOMF(1)='fort.11'
        CDNOM=' '
        CLFSORT(1)='INCONNU'
        LLNOMM=.FALSE.
        CALL INITOPTIONS 
        CALL GETOPTION ('--fa-file-in', CDNOMF(1), MND = .FALSE., 
     >                  USE = "Input file")
        CALL GETOPTION ('--grib-file', CLFSORT(1), MND = .FALSE., 
     >                  USE = "Grib output file")
        CALL GETOPTION ('--fa-file-out', CLFA, MND = .FALSE., 
     >                  USE = "FA output file")
        CALL GETOPTION ('--numod', INUMOD, USE = "Process id",
     >                  MND = .FALSE.)
        CALL GETOPTION ('--hoper', CHOPER, MND = .FALSE.)
        CALL GETOPTION ('--lon360', LLON360, 
     >        USE = "Force longitudes in 0..360")
        ITUNIT=1
        CALL GETOPTION ('--tunit', ITUNIT)
        CALL GETOPTION ('--only', CLONLY)
        CALL GETOPTION ('--skip', CLSKIP)
        CALL CHECKOPTIONS ()
        IF (.NOT. ASSOCIATED (CLONLY)) ALLOCATE (CLONLY (0))
        IF (.NOT. ASSOCIATED (CLSKIP)) ALLOCATE (CLSKIP (0))
        LLNOMM = CDNOMF(1) /= 'fort.11'
        LLFA   = CLFA /= ''
!
        WRITE(KULOUT,*) ' -----------------------------'
        WRITE(KULOUT,*)  '  PROGRAMME PROGRID           '
        WRITE(KULOUT,*) ' -----------------------------'
!
! 0.1   fichier DAPDIR existe
!
        INQUIRE(FILE='DAPDIR',EXIST=LLEXIST)
        IF (LLEXIST) THEN
!
        WRITE(KULOUT,*) ' APPEL A DAPDIR'
        WRITE(KULOUT,*) ' OPTION OBSOLETE !!! '
        WRITE(KULOUT,*) ' -----------------------------'
!       appel du fichier DAPDIR
        OPEN(UNIT=ILEC,FILE='DAPDIR',FORM='FORMATTED',ERR=100)
        READ(UNIT=ILEC,FMT='(A4,I3.3)',ERR=100,END=100) CAT,INUMOD
        READ(UNIT=ILEC,FMT='(A6,A1)',ERR=100,END=100) COMPA,CHOPER
        READ(UNIT=ILEC,FMT='(A7,A3)',ERR=100,END=100) CBAVAR,CBAVE
!    test pour previ saisonniere
         READ(UNIT=ILEC,FMT='(A5,I3.3)',ERR=100,END=100) CATS,ISCI
!    pour la prevision PEACE
         READ(UNIT=ILEC,FMT='(A5,I3.3)',ERR=100,END=100) CATZ,ISCIZ
!    pout ka prevision CTPINI
         READ(UNIT=ILEC,FMT='(A5,I3.3)',ERR=100,END=100) CDEC,IHCTPI
100     CONTINUE
!
!        initialisation par defaut de lecture
!
           IF(CBAVE.EQ.'OUI'.OR.CBAVE.EQ.'oui') THEN
           LLBAVE=.TRUE.
           ENDIF
!
        ELSE
!
!  0.2  appel par namelist
!
!
        INQUIRE(FILE='fort.4',EXIST=LLEXISTN)
        IF (LLEXISTN) THEN
!
        WRITE(KULOUT,*) ' APPEL  PAR  NAMELIST '
        WRITE(KULOUT,*) ' ----------------------------'

        OPEN(IULNAM,STATUS='UNKNOWN')

        ITUNIT = 1
!
        READ(IULNAM,NAML,END=1000)
!

        WRITE(*,*) ' NB DE FICHIER A TRAITER',NBDOM
        WRITE(*,*) ' LISTE DES FICHIERS A TRAITER ',
     &         (CDNOMF(IN),IN=1,NBDOM)
!
        LLNOMM=.TRUE.
!
        ELSE
!
!  0.3   NI DAPDIR NI NAMELIST
!
         WRITE(KULOUT,*) ' ATTENTION  CAUTION '
         WRITE(KULOUT,*) ' NI NAMELIST NI DAPDIR '
         WRITE(KULOUT,*) ' fort.11 et autres params PAR DEFAUT '
         LLBAVE=.TRUE.
!
         ENDIF
!
         ENDIF
!
!    suite initialisation
           IF(CHOPER.NE.'C'.AND.CHOPER.NE.'K'
     &      .AND.CHOPER.NE.'X'.AND.CHOPER.NE.'L') THEN
           CHOPER='K'
           ENDIF
!
           IF(ISCI.NE.84.and.ISCI.NE.85) THEN
           WRITE(KULOUT,*) ' **************************** '
           WRITE(KULOUT,*) ' Attention Numero centre ',ISCI
           WRITE(KULOUT,*) ' ***************************** '
           ENDIF
!
         WRITE(KULOUT,*) ' ------------------------------------'
!
! ------------------------- boucle n Domaine
        DO IN=1,NBDOM
!
        WRITE (*,*) ' TRAITEMENT DU FICHIER ', CDNOMF(IN),IN
!
        INQUIRE(FILE=CDNOMF(IN),EXIST=LLEXIST)
!
         IF(LLEXIST) THEN
!
!       1./RECUPERATION DU CADRE DU FICHIER ARPEGE EN ENTREE
!
!       1.0/ INITIALISATION
!       unite d'entree
        IUFD=10+IN
        LLERFA=.FALSE.
        LLIMST=.FALSE.
        IF (LLNOMM) CDNOM=CDNOMF(IN)
!        cas fort.11 ou nom de fichier implicite
        CADRE="C"//CDNOMF(IN)(1:15)
        ICHALU=0
!
!      INIMES et le CALL LFIDEB sont necessaires pour debugger LFI/et LFA
!        INIMES=2
!        CALL LFIDEB(.TRUE.)
!
!       1.1/ OUVERTURE DU FICHIER ARPEGE
!
        CALL FAITOU(IREP,IUFD,LLNOMM,CDNOM,'UNKNOWN',LLERFA,
     &            LLIMST,INIMES,IBARP,IBARI,CADRE)
!
!
!       1.2/ LECTURE  ET TEST DU CADRE DU FICHIER ARPEGE
!
        IF (LLBAVE)  THEN
          LLOUT=.TRUE.
          CALL LFILAF(IREP,IUFD,LLOUT)
        ENDIF
!
        CALL LFINFO(IREP,IUFD,'CADRE-DIMENSIONS',ILGA,IPOSEX)
        IF (IREP.NE.0) THEN
                GOTO 1001
        ELSEIF (ILGA.EQ.0) THEN
                IREP=-60
                GOTO 1001
        ELSEIF (ILGA.NE.5) THEN
                IREP=-61
                GOTO 1001
        ENDIF
!
       CALL LFILEC (IREP,IUFD,'CADRE-DIMENSIONS',IDIM_64,ILGA)
!
        INLATI=INT(IDIM_64(2))
        INXLON=INT(IDIM_64(3))
	INIVER=INT(IDIM_64(4))
!
        IF (ALLOCATED(ZMASK)) DEALLOCATE(ZMASK)
        ALLOCATE (ZMASK (INLATI*INXLON))
        CALL FACILE (IREP,IUFD,'GEO',0,'MASK.FPOS',ZMASK,.FALSE.)
        LLMASK = IREP .EQ. 0
!
        CALL LFINFO(IREP,IUFD,'CADRE-SINLATITUD',ILGA,IPOSEX)
!
        IF (IREP.NE.0) THEN
                GOTO 1001
        ELSEIF (ILGA.EQ.0) THEN
                IREP=-60
                GOTO 1001
        ELSEIF (ILGA.NE.18) THEN
                IREP=-61
                GOTO 1001
        ENDIF
!
      CALL LFILEC(IREP,IUFD,'CADRE-SINLATITUD',ZGEOM,ILGA)
!
!      2 .0/ RECUPERATION DE LA DATE
!               COMME CECI POUR BIEN SE POSITIONNER AU DEBUT DES CHAMPS !
!
        CALL LFINFO(IREP,IUFD,'DATE-DES-DONNEES',ILGA,IPOSEX)
      IF (IREP.NE.0) THEN
                GOTO 1001
        ELSEIF (ILGA.EQ.0) THEN
                IREP=-60
                GOTO 1001
        ELSEIF (ILGA.NE.11) THEN
                IREP=-61
                GOTO 1001
        ENDIF
!
        CALL FADIEX(IREP,IUFD,KDATE)
!
        WRITE(KULOUT,*) '---------------------------------------'
        WRITE(KULOUT,*) ' DATE LUE SUR LE FICHIER A TRAITER'
        WRITE(KULOUT,*) (KDATE(JJ),JJ=1,22)
        WRITE(KULOUT,*) '---------------------------------------'
        IF(ISCI.EQ.84) THEN
        WRITE(KULOUT,*) ' '
        WRITE(KULOUT,*) ' PREVISION SPECIALE  Indice Run ',INUMOD
        WRITE(KULOUT,*) '  '

        WRITE(KULOUT,*) '  '
        ENDIF
!
        IF(ISCIZ.NE.0) THEN
        WRITE(KULOUT,*) ' '
        WRITE(KULOUT,*) ' PREVISION PEACE Indice Run ',ISCIZ
        WRITE(KULOUT,*) '  '

        WRITE(KULOUT,*) '  '
        ENDIF
!
!       3.0/ DETERMINATION DU DOMAINE ET CONTROLE
!
        IF(ZGEOM(1).GE.0 ) THEN
!       ancienne geometrie
        CALL PRODOM(INLATI,INXLON,ZGEOM(4),ZGEOM(5),ZGEOM(6),ZGEOM(7),
     &                     PLONW,PLATS,PLONE,PLATN,CDOMT,LLBAVE,LLON360)
        ELSE
!       nouvelle geometrie
        CALL PRODOM(INLATI,INXLON,ZGEOM(13),ZGEOM(14),ZGEOM(15),
     &  ZGEOM(16),PLONW,PLATS,PLONE,PLATN,CDOMT,LLBAVE,LLON360)
        ENDIF

!
!       4.0/ OUVERTURE DU FICHIER DE SORTIE GRIBE
!
        IULSOR=30+IN
!
        IF(CLFSORT(IN).NE.'INCONNU') THEN
!          nom implicite du fichier
        CLFSOR=CLFSORT(IN)
!
        ELSEIF(CDNOMF(IN).NE.'fort.11') THEN
!           nom trouve en decortiquant le fichier d entree
        CLFSOR='GRID'//CDNOMF(IN) (7:13)
!
        ELSE
!            cas fort.11
        CLFSOR='GRID'//CDOMT
!
        ENDIF
!
        IF (LLFA) THEN
        INBARP=0
        INBARI=0
        IULSOR=0
        CALL SYSTEM ('rm -f '//TRIM (CLFA))
        CALL FAITOU(IREP,IULSOR,.TRUE.,CLFA,'UNKNOWN',.TRUE.,
     &            .TRUE.,2,INBARP,INBARI,CADRE)
        CALL FANDAX(IREP,IULSOR,KDATE)
        ELSE
        CALL PBOPEN(IULSOR,CLFSOR,CLMSOR,IREPON)
        IF (IREPON.NE.0) THEN
        GO TO 1003
        ENDIF
        ENDIF
!
        WRITE(KULOUT,*) ' -----------------------------'
        WRITE(KULOUT,*) ' FICHIER SORTIE ',CLFSOR
        WRITE(KULOUT,*) ' -----------------------------'

!
!       5.0/ PREFACE DU FICHIER GRIB
!
	CALL PROFAC(KDATE,INUMOD,ISCI,ISCIZ,PLATS,PLATN,
     &      PLONW,PLONE,INXLON,INLATI,KSEC1,KSEC2,IHCTPI,
     &      LLON360)
!
!      6.0 / TRAITEMENT DES CHAMPS
!
        ICHAAL=IBARI -7
!
        WRITE(KULOUT,*) ' NOMBRE DE CHAMPS A LIRE ',ICHAAL
!
	CALL PROLEC(IUFD,ICHAAL,IULSOR,INXLON,INLATI,
     &               KDATE,CDOMT,ICHALU,LLBAVE,
     &   KSEC1,KSEC2,KFCC,CHOPER,IHCTPI,LLMASK,ZMASK,ITUNIT,LLFA,
     &   CLONLY,SIZE (CLONLY),CLSKIP,SIZE (CLSKIP))
!
        WRITE(KULOUT,*) ' NOMBRE DE CHAMPS LU ET ECRITS ',ICHALU
!
        WRITE(KULOUT,*) '-----------------------------------------'
!
        CALL LFIFER(IREP,IUFD,.TRUE.)
!
        IF (LLFA) THEN
        CALL FAIRME (IREP,IULSOR,'KEEP')
        ELSE
        CALL PBCLOSE (IULSOR,IREPON)
        IF (IREPON.NE.0) THEN
        GO TO 1003
        ENDIF
        ENDIF
        WRITE(KULOUT,*) '------- FIN TRAITEMENT FICHIER ----------'
!
        ELSE
!
        WRITE(KULOUT,*) ' Fichier de donnees INEXISTANT '
        ENDIF
!
        ENDDO
!
        IF (ALLOCATED(ZMASK)) DEALLOCATE(ZMASK)
        STOP
1000    WRITE(KULOUT,*) 'ERREUR NAMELIST fort.4'
        IF (ALLOCATED(ZMASK)) DEALLOCATE(ZMASK)
        STOP 10
1001    WRITE(KULOUT,*) ' ERREUR DANS LE FICHIER LFI : ',IREP
        IF (ALLOCATED(ZMASK)) DEALLOCATE(ZMASK)
        STOP 11
1003    WRITE(KULOUT,*) ' PROBLEME FICHIER SORTIE ',IULSOR,IREPON
        IF (ALLOCATED(ZMASK)) DEALLOCATE(ZMASK)
        STOP 13

        END PROGRAM PROGRID

