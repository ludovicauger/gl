      SUBROUTINE PROFAC(KDATE,KNUMOD,KSCI,KSCIZ,PLATS,PLATN,            &
     &                     PLONW,PLONE,KNXLON,KNLATI,                   &
     &      KSEC1,KSEC2,KHCTPI,LDLON360)
!
!       BUT:
!       -----
!       DEFINITION DE L'ENTETE GRIB DU CHAMP
!
!       METHODE.
!       ---------
!
!        REFERENCE.
!       -----------
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT     20/09/95
!
!        MODIFICATIONS.
!        --------------
!        JMA 29/5/97 an 2000 =/ du 21 siecle
!        JMA 1/98 f90 etc...
!        JMA 7/9/99 modification jour/heure pour previ saisonniere
!        JMA 24/01/01 ajout pour previ saisonniere indice suplementaire
!        JMA 17/10/02 ajout pour previ PEACE indice sous-centre ISCIZ
!        JMA 29/11/05  test changement echeance pour CTPINI numod 174 173
!        JMA 31/01/06  changement prevision/analyse pour CTPINI numod 174 173
!        JMA 20/03/06  changement pour vraie oh pour CTPINI numod 174 173
!        JMA 02/08/06 introduction reseau 18h pour CTPINI numod 174 173
!-------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!
        INTEGER(KIND=JPIM),DIMENSION(11) :: KDATE
        INTEGER(KIND=JPIM) :: KNUMOD
        INTEGER(KIND=JPIM) :: KSCI
        INTEGER(KIND=JPIM) :: KSCIZ
        INTEGER(KIND=JPIM) :: KHCTPI
        REAL(KIND=JPRB) :: PLATS
        REAL(KIND=JPRB) :: PLATN
        REAL(KIND=JPRB) :: PLONW
        REAL(KIND=JPRB) :: PLONE
        INTEGER(KIND=JPIM) :: KNXLON
        INTEGER(KIND=JPIM) :: KNLATI
        LOGICAL :: LDLON360
!
        INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
        INTEGER(KIND=JPIM),DIMENSION(22) :: KSEC2
!      parameter for GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
!
        REAL(KIND=JPRB) :: ZLATS,ZLATN,ZLONW,ZLONE,ZI,ZJ
!
!     1.0 Initialisation des tableaux ksec1,ksec2 et debut ksec4
!
         KSEC1=0
         KSEC2=0
!      1.1 initialisation raffinee
!      un certain nombre d'elements ne dependant pas des tableaux
!          d'entree  ksec1(2,4,5,14,15,21) ksec2(1,6,11)
!
!
!         Flag section 3 omis si je lis bien
!
          KSEC1(5)= 128
!
!     GRID DEFINITION  voir WMO table n³9 que fisco n a pas trouve !!
!
          KSEC1(4)= 255
!
! et maintenant, et maintenant  KSEC2
!
!          DATA REPRESENTATION, chic un spectacle !
!                                DE LAT/LON c'est d'un chic ...
           KSEC2(1)=0
!
!          RESOLUTION FLAG
!
           KSEC2(6)= 128
!
!          SCANNING MODE FLAG code table 8
!
           KSEC2(11) = 0
!
!
!          IDENTIFICATION du MODELE PAR DEFAUT EN DOUBLE
!
           IF (KDATE(7).GT.0) THEN
!   ___________prevision
           KSEC1(3)=212
                 ELSE
! ______________analyse
           KSEC1(3)=202
           ENDIF
           IF (KDATE(9).EQ.1) THEN
!   ___________prevision car analyse initialisee
           KSEC1(3) =212
           ENDIF
!
           IF(KNUMOD.NE.-999) KSEC1(3) =  KNUMOD
!
!          IDENTIFICATION D'ORIGINE  ... Cocorico
!
           KSEC1(2) = KSCI
!
!          And NOW ANNEE MOIS JOUR HEURE DU RESEAU
!
!          ARTICLE DATE  CEUX que l'on a lu
!          ceci sans aucun controle !!!!
!          et attention au champs TMIN/TMA!
!          pour le calcul des echeances !!!
!
            KSEC1(10)= 1+ MOD(KDATE(1)-1 ,100)
! rappel convention GRIB 2000   an 100 siecle 20
!                        2001   an   1  siecle 21
!
!       ET ceci est le siecle de reference !
!       modif pour eviter l'an 2000 et le faux 21 siecle
!
            KSEC1(21)= ( 1 + (KDATE(1)-1)/100 )
!-
!   modification d echeance pour CTPINI n` modele 173 ( arpege) 174 (aladin)
!
         IF (KNUMOD.EQ.173.OR.KNUMOD.EQ.174) THEN
!    pour  reseau 3,9,15,21 KHCTPI=3
!    pour reseau  0         KHCTPI=0
!    pour reseau  6   2 cas KHCTPI=0 ou KHCTPI=6
!    pour reseau  18   2 cas KHCTPI=0 ou KHCTPI=6

             KDATE(4)=KDATE(4) - KHCTPI
!  ------------ on peut changer de jour
             IF (KDATE(4).LT.0) THEN
!        PROBLEM  reseau NEGATIF
!                   il faut changer de jour
             KDATE(4)= KDATE(4)+ 24
             KDATE(3)= KDATE(3)-1
!    on diminue d'un jour
              IF(KDATE(3).LE.0) THEN
!    il faut diminuer d un mois
              KDATE(2)=KDATE(2) -1
!
               IF(KDATE(2).LE.0) THEN
!      il faut changer d'annee
               KDATE(2)=12
!    attention annee deja transferee
               KDATE(1)=KDATE(1)-1
               KSEC1(10)=KSEC1(10) -1
               ENDIF
!     il faut traiter le nombre de jour
               KDATE(3)= 31
!   ou 30 ou 29 ou 28
              IF(KDATE(2).EQ.4.OR.KDATE(2).EQ.6.OR.                     &
     &        KDATE(2).EQ.9.OR.KDATE(2).EQ.11) THEN
                KDATE(3)=30
              ENDIF
              IF(KDATE(2).EQ.2) THEN
!    et  oui c est  FEVRIER
                KDATE(3)=28
                IF ( MOD(KDATE(1),400).EQ.0                             &
     &            .OR.(MOD(KDATE(1),4).EQ.0                             &
     &          .AND.MOD(KDATE(1),100).NE.0) ) THEN
                KDATE(3)=29
                ENDIF
              ENDIF
             ENDIF
            ENDIF
!   ---------------
             KDATE(7)=KDATE(7) + KHCTPI
             IF(KDATE(9).NE.0.AND.KHCTPI.NE.0) KDATE(9)=0
!            passage prevision forcee

             WRITE(*,*) '**************************************'
             WRITE(*,*) ' CAUTION changement heure ech possible'
             WRITE(*,*) '**************************************'
             WRITE(*,*) ' CAUSE NUMERO MODELE  : ',KNUMOD
             WRITE(*,*) 'HEURE : ',KDATE(4),' ECH : ',KDATE(7)
             WRITE(*,*) ' KHCTPI  c.a.d decalage : ',KHCTPI
             WRITE(*,*) '**************************************'
        ENDIF
!       modification pour les prevision saisonnieres
            IF(( KSCI.EQ.85.AND.KNUMOD.EQ.75).OR.                       &
     &   (KSCI.EQ.84.AND.(KNUMOD.GE.101.AND.KNUMOD.LE.131)))            &
     &                              THEN

!           d  heure en jour  !
            KDATE(6)=2
            KDATE(7)=KDATE(7)/24
            KDATE(8)=KDATE(8)/24
            ENDIF
!
!   du a la prevision PEACE ajout de l'indice du run
!              qui est mis a l emplacement du sous-centre
!
            KSEC1(22)=KSCIZ

!
!       Maintenant le domaine et ses coordonnees
!       attention les donnees de grib doivent etre en 1000 eme de degre
!
         ZLATS=PLATS*1000.0_JPRB
         ZLATN=PLATN*1000.0_JPRB
         ZLONW=PLONW*1000.0_JPRB
         ZLONE=PLONE*1000.0_JPRB
!
!        Nombre de points suivant une latitude
!
         KSEC2(2)= KNXLON
!
!        Nombre de points suivant une longitude
!
         KSEC2(3)= KNLATI
!
!
!        Increment suivant une latitude
!
         IF (LDLON360) THEN
           ZI = MODULO (ZLONE-ZLONW, 360000._8)
         ELSE
           ZI=ABS(ZLONW-ZLONE)
           IF(ZI.EQ.0.0_JPRB) THEN
           ZI=360000.0_JPRB
           ENDIF
         ENDIF
         KSEC2(9)=NINT(ZI/ REAL(KNXLON-1,KIND=JPRB))
!
!        Increment suivant une longitude
!
         ZJ= NINT(ZLATN-ZLATS)
!
         KSEC2(10)= NINT(ZJ/REAL(KNLATI-1,KIND=JPRB) )
!        Origine : latitude et longitude
!
         KSEC2(4)= NINT( ZLATN )
         KSEC2(5)= NINT( ZLONW )
!
!        Dernier point : latitude et longitude
!
         KSEC2(7)= NINT (ZLATS)
         KSEC2(8)= NINT (ZLONE)
!
        RETURN
        ENDSUBROUTINE PROFAC

