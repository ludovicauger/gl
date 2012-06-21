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
!
!------------------------------------------------------------------
!
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA	
        INTEGER,PARAMETER  :: JPINTLEN=8
	
!                        fichier de directive
!    
        INTEGER :: ILEC=97
        INTEGER :: INUMOD
        CHARACTER (LEN=4) :: CATC
        CHARACTER (LEN=7) :: CBAVAR
        CHARACTER (LEN=3) :: CBAVE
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
        CHARACTER (LEN=8 )   :: CDOMT
!                          domaine 	
       INTEGER,DIMENSION(37) :: KSEC1
!   	    parameter for GRIB code section 1
       INTEGER,DIMENSION(22) :: KSEC2
!      parameter for GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
        INTEGER              ::  KFCC
!        	  KFCC = KSEC4(2) for GRIB data section 4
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
!                      Valeur par defaut de DAPDIR

        call sampstart   !cvj
        LLBAVE=.FALSE.
        INUMOD=-999
!
        OPEN(UNIT=ILEC,FILE='DAPDIR',FORM='FORMATTED',ERR=100)
        READ(UNIT=ILEC,FMT='(A4,I3.3)',ERR=100,END=100) CATC,INUMOD
        READ(UNIT=ILEC,FMT='(A7,A3)',ERR=100,END=100) CBAVAR,CBAVE
!
        IF(CBAVE.EQ.'OUI'.OR.CBAVE.EQ.'oui') THEN
        LLBAVE=.TRUE.
        ELSE
        LLBAVE=.FALSE.
        ENDIF
!
100     CONTINUE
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
!       1.1/ OUVERTURE DU FICHIER ARPEGE
!
        CALL FAITOU(IREP,IUFD,LLNOMM,' ','UNKNOWN',LLERFA,
     &            LLIMST,INIMES,IBARP,IBARI,CADRE)
!
!      1.2/ TEST FICHIER FULLPOS OU CLIMATOLOGIE DE SURFACE
!
        IF(INUMOD.NE.255) THEN
!       cas non climatique
           CALL LFINFO(IREP,IUFD,'FULLPOS',ILGA,IPOSEX)
!
        	IF (IREP.NE.0) THEN
        	GOTO 1002
                ELSEIF (ILGA.NE.1) THEN
        	IREP=-61
        	GOTO 1002
                ENDIF
        ELSE
          CALL LFINFO(IREP,IUFD,'Const.Clim.Surfa',ILGA,IPOSEX)
!
                IF (IREP.NE.0) THEN
        	GOTO 1004
                ELSEIF (ILGA.NE.1) THEN
        	IREP=-61
        	GOTO 1004
                ENDIF
        ENDIF
!
!       1.3/ LECTURE  ET TEST DU CADRE DU FICHIER ARPEGE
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
	CALL PROFAC(KDATE,INUMOD,PLATS,PLATN,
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
     &   KSEC1,KSEC2,KFCC)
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
        call sampstop   ! cvj
        STOP 
1001    WRITE(KULOUT,*) ' ERREUR DANS LE FICHIER LFI : ',IREP
        STOP 11
1002    WRITE(KULOUT,*) ' CE N EST PAS UN FICHIER FULLPOS'
        STOP 12
1003    WRITE(KULOUT,*) ' PROBLEME FICHIER SORTIE ',IULSOR,IREPON
	STOP 13
1004    WRITE(KULOUT,*) ' CE N EST PAS UN FICHIER CLIM '
        STOP 14
        END
