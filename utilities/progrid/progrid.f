        PROGRAM PROGRID
!
! ***** PROGRAMME LISANT UN FICHIER ARPEGE/ALADIN ET ECRIVANT EN GRIB
!
!       BUT.
!      ------
!
! 	CE PROGRAMME LIT UN FICHIER LFI ISSU DU TRAITEMENT FULL-POS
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
!------------------------------------------------------------------
!
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA	
        INTEGER,PARAMETER  :: JPINTLEN=8
	
!                        fichier de directive
!    
        INTEGER :: ILEC=97
        INTEGER :: INUMOD
        INTEGER :: ISCI
        CHARACTER (LEN=4) :: CAT
        CHARACTER (LEN=5) :: CATS
        CHARACTER (LEN=7) :: CBAVAR
        CHARACTER (LEN=3) :: CBAVE
        CHARACTER (LEN=6) :: COMPA
        CHARACTER (LEN=1) :: CHOPER
!     compression du compactage  maxi(K) ou mini(C)        
	LOGICAL  :: LLBAVE
!
!                                Fichier d'entree
!
        INTEGER  :: IUFD=11	
	INTEGER  :: INIMES=1
        INTEGER  :: IBARP=1
	INTEGER  :: IREP,IBARI,ILGA,IPOSEX
	INTEGER  :: INLATI,INXLON,INIVER 
	INTEGER  :: JI,JJ
	REAL     :: PLONW,PLATS,PLONE,PLATN
	INTEGER  :: ICHAAL
	INTEGER  :: ICHALU 
        LOGICAL  ::  LLNOMM, LLERFA, LLIMST
        LOGICAL  ::  LLOUT		
	REAL,DIMENSION(18)   ::  ZGEOM
	CHARACTER (LEN=16)   :: CADRE
!	
	INTEGER KDATE(11)
!    Interface 64 bits avec l' auxilaire  :  
        INTEGER(KIND=JPINTLEN) IDIM_64(5)
        INTEGER(KIND=JPINTLEN) IDATE_64(11)		
!        	
!        Fichier de sortie 
        INTEGER            ::  IULSOR,IREPON
        CHARACTER(LEN=128) ::  CLFSOR
        CHARACTER (LEN=1)  :: CLMSOR='w'	
!
        CHARACTER (LEN=12 )   :: CDOMT
!                          domaine 	
       INTEGER,DIMENSION(37) :: KSEC1
!   	    parameter for GRIB code section 1
       INTEGER,DIMENSION(22) :: KSEC2
!      parameter for GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
        INTEGER              ::  KFCC
!        	  KFCC = KSEC4(2) for GRIB data section 4
!
 
!        
        INTEGER              :: KULOUT=6
!  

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
!                      Valeur par defaut de DAPDIR
        LLBAVE=.FALSE.
        INUMOD=-999
        ISCI=85   
        CHOPER='C'
!
        OPEN(UNIT=ILEC,FILE='DAPDIR',FORM='FORMATTED',ERR=100)
        READ(UNIT=ILEC,FMT='(A4,I3.3)',ERR=100,END=100) CAT,INUMOD
        READ(UNIT=ILEC,FMT='(A6,A1)',ERR=100,END=100) COMPA,CHOPER
        READ(UNIT=ILEC,FMT='(A7,A3)',ERR=100,END=100) CBAVAR,CBAVE
!    test pour previ saisonniere
         READ(UNIT=ILEC,FMT='(A5,I3.3)',ERR=100,END=100) CATS,ISCI
!
100     CONTINUE
!
!        initialisation par defaut de lecture 
! 
        IF(CBAVE.EQ.'OUI'.OR.CBAVE.EQ.'oui') THEN
        LLBAVE=.TRUE.
        ENDIF
        IF(CHOPER.NE.'C'.AND.CHOPER.NE.'K') THEN
        CHOPER='C'
        ENDIF
        IF(ISCI.NE.84.and.ISCI.NE.85) THEN
        ISCI=85
        WRITE(KULOUT,*) ' *********************************** '
        WRITE(KULOUT,*) '   Attention forcage Numero de centre'
        WRITE(KULOUT,*) ' ************************************ '
        ENDIF

!
!
!       1./RECUPERATION DU CADRE DU FICHIER ARPEGE EN ENTREE
!
! 	1.0/ INITIALISATION
!      	unite d'entree

        LLNOMM=.FALSE.
        LLERFA=.FALSE.
        LLIMST=.FALSE.
	CADRE='FULLPOS'
!	
!      INIMES et le CALL LFIDEB sont necessaires pour debugger LFI/et LFA	
!        INIMES=2
!        CALL LFIDEB(.TRUE.)
!
!       1.1/ OUVERTURE DU FICHIER ARPEGE
!
        CALL FAITOU(IREP,IUFD,LLNOMM,' ','UNKNOWN',LLERFA,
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
!       	COMME CECI POUR BIEN SE POSITIONNER AU DEBUT DES CHAMPS !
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
	CALL LFILEC(IREP,IUFD,'DATE-DES-DONNEES',IDATE_64,ILGA)
!
        DO JI=1,11
        KDATE(JI)=INT(IDATE_64(JI))
        ENDDO
!       
        WRITE(KULOUT,*) '---------------------------------------'
        WRITE(KULOUT,*) ' DATE LUE SUR LE FICHIER A TRAITER'
        WRITE(KULOUT,*) (KDATE(JJ),JJ=1,11)
        WRITE(KULOUT,*) '---------------------------------------'
        IF(ISCI.EQ.84) THEN
        WRITE(KULOUT,*) ' '
        WRITE(KULOUT,*) ' PREVISION SPECIALE  Indice Run ',INUMOD
        WRITE(KULOUT,*) '  '

        WRITE(KULOUT,*) '  ' 
        ENDIF
!
!       3.0/ DETERMINATION DU DOMAINE ET CONTROLE
!
	CALL PRODOM(INLATI,INXLON,ZGEOM(4),ZGEOM(5),ZGEOM(6),ZGEOM(7),
     &                     PLONW,PLATS,PLONE,PLATN,CDOMT,LLBAVE)

!
!       4.0/ OUVERTURE DU FICHIER DE SORTIE GRIBE
!
	CLFSOR='GRID'//CDOMT 
	CALL PBOPEN(IULSOR,CLFSOR,CLMSOR,IREPON)
        IF (IREPON.NE.0) THEN
        GO TO 1003 
        ENDIF
!	
	IF(LLBAVE) WRITE(KULOUT,*) 'UNITE DE SORTIE ',IULSOR
	
!
!    	5.0/ PREFACE DU FICHIER GRIB
!
	CALL PROFAC(KDATE,INUMOD,ISCI,PLATS,PLATN,
     &      PLONW,PLONE,INXLON,INLATI,KSEC1,KSEC2,KFCC)
!
!      6.0 / TRAITEMENT DES CHAMPS
!
	ICHAAL=IBARI -7
!
	WRITE(KULOUT,*) ' NOMBRE DE CHAMPS A LIRE ',ICHAAL
!
	CALL PROLEC(IUFD,ICHAAL,IULSOR,INXLON,INLATI,
     &               KDATE,CDOMT,ICHALU,LLBAVE,
     &   KSEC1,KSEC2,KFCC,CHOPER)
!
	WRITE(KULOUT,*) ' NOMBRE DE CHAMPS LU ET ECRITS ',ICHALU
!
        WRITE(KULOUT,*) '-----------------------------------------'
!
        CALL LFIFER(IREP,IUFD,.TRUE.)
!
        CALL PBCLOSE (IULSOR,IREPON)
	IF (IREPON.NE.0) THEN
        GO TO 1003
        ENDIF
!	
        STOP 
1001    WRITE(KULOUT,*) ' ERREUR DANS LE FICHIER LFI : ',IREP
        STOP 11
1003    WRITE(KULOUT,*) ' PROBLEME FICHIER SORTIE ',IULSOR,IREPON
	STOP 13
        END
