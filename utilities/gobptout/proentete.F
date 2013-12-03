      SUBROUTINE PROENTETE(IUFD,KNUMOD,KDATE,KSEC1)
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
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT     21/7/98
!
!        MODIFICATIONS.
!        --------------
!                                           6/7/08
!
!-------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!
!                         Nb de bits pour les entiers 64 sur FA
        INTEGER(KIND=JPIM),PARAMETER  :: JPINTLEN=8
        INTEGER(KIND=JPIM) :: IUFD
!
        INTEGER(KIND=JPIM),DIMENSION(11) :: KDATE
!    Interface 64 bits avec l' auxilaire  :
        INTEGER(KIND=JPINTLEN) :: IDATE_64(11)
!
        INTEGER(KIND=JPIM) :: KNUMOD
!
        INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
        INTEGER(KIND=JPIM) :: ILGA,IPOSEX,IREP,JI,JJ
!
        INTEGER(KIND=JPIM) :: KULOUT=6
!
!      1 .0/ RECUPERATION DE LA DATE
!               COMME CECI POUR BIEN SE POSITIONNER AU DEBUT DES CHAMPS !
!
        CALL LFINFO(IREP,IUFD,'DATE-DES-DONNEES',ILGA,IPOSEX)
        IF (IREP.NE.0) THEN
            WRITE(KULOUT,*) ' ERREUR DANS LE FICHIER LFI : ',IUFD,IREP
            STOP 11
        ELSEIF (ILGA.EQ.0) THEN
             WRITE(KULOUT,*) ' ERREUR DANS LE FICHIER LFI : ',IUFD,ILGA
             STOP 11
         ELSEIF (ILGA.NE.11) THEN
             WRITE(KULOUT,*) ' ERREUR DANS LE FICHIER LFI : ',IUFD,ILGA
             STOP 11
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
!
!    2.0 Initialisation des tableaux ksec1
!              initialisation raffinee
!      un certain nombre d'elements ne dependant pas des tableaux
!          d'entree  ksec1(2,4,5,14,15,21)
!
         KSEC1=0
!
!         Flag section 3 omis si je lis bien
!
          KSEC1(5)= 128
!
!     GRID DEFINITION  voir WMO table n³9 que fisco n a pas trouve !!
!
          KSEC1(4)= 255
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
           KSEC1(2) =  85
!
!          And NOW ANNEE SIECLE  DU RESEAU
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
!
        RETURN
        ENDSUBROUTINE PROENTETE
