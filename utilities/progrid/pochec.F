        SUBROUTINE POCHEC(CDOMT,KSEC1,KHCTPI)
!
!        CETTE SUBROUTINE CHANGE L ECHEANCE POUR LA TMIN TMAX
!        QUI REPRESENTE UNE QUANTITE ENTRE DEUX
!          ECHEANCES CONSECUTIVES
!
!        EN ENTREE : CDOMT DOMAINE TRAITEE CAR SUIVANT LE DOMAINE
!                           LES ECHEANCES VARIENT
!                    KSEC1 ( 3 13 16 et 15 )
!                    KHCTPI decalage prevision CTPINI
!        EN SORTIE : KSEC1  ( 16 17 18 ) modifiÅs ou non
!
!
!        REMARQUE: ATTENTION aux domaines et au modele
!
!        AUTEUR : BOF A l'origine copie sur Philippe Cau
!
!                 Gestion en fonction des heures de rezo
!                 et des domaines et des numeros de modeles
!
!         cas particulier assimilation et previ saisonniere
!       ----------- plus de table en dur plus de fichier dec 2010
!
!           On considere que cette subroutine peut etre appellÅe
!              deux fois pour gerer Tmin et Tmax (emploi de LPASS)
!
!        DATE : 28/09/95
!
!        MODIF : JMA 04/01/96 supression n³ modele
!                JMA 19/1/98 remodellage tableau f90
!                JMA 7/9/99  previ saisonniere
!                JMA 7/04/2000 tableau d echeance nouvelle formule
!                           et appel a un fichier pour affiner
!                JMA 24/01/00 previ saisonniere suite
!                JMA 12/08/02 test directement le fichier fullpos
!                             en cas de prevision  ksec1(19)=echeance precedente
!                             on conserve les data et le fichier referant pour
!                             les vieux fulllpos
!                JMA 16/12/2010 on enleve fichier et table en dur
!                                 on garde cdomt par precaution
!------------------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!
        CHARACTER(LEN=*) :: CDOMT
!                       nom du domaine
        INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
        INTEGER(KIND=JPIM) :: KULOUT=6
        INTEGER(KIND=JPIM) :: KHCTPI
!
!
!
       INTEGER(KIND=JPIM),SAVE :: IDEB=0
       INTEGER(KIND=JPIM),SAVE :: IFIN=0
       INTEGER(KIND=JPIM),SAVE :: IECA=0
       LOGICAL ,SAVE :: LPASS=.FALSE.
!     conservation dans le sous programme pour eviter un double travail
! -----------------------------------------------------------------------
!
!        1 test de passage
!
        IF (LPASS.AND.KSEC1(16).EQ.IFIN) THEN
!  deuxieme passage on ne refait pas les memes manipulations
!   si l echeance est la meme et sauf "plantage" au premier
!   passage  car dans ce cas IFIN=0
!
         KSEC1(16)=IDEB
         KSEC1(17)=IFIN
         KSEC1(18)=IECA
         LPASS=.FALSE.
         RETURN
        ENDIF
!
           LPASS=.TRUE.
!
!         2. test si echeance superieure a 0
!
           IF (KSEC1(16).EQ.0) RETURN

!         3. Cas Previ saisonniere
!
          IF(KSEC1(15).EQ.2.AND.                                        &
     & (KSEC1(2).EQ.85.AND.KSEC1(3).EQ.75).OR.                          &
     & (KSEC1(2).EQ.84.AND.(KSEC1(3).GE.101.AND.KSEC1(3).LE.131)))      &
     &                                            THEN
!
!         previ saisonniere ( ce sont des jours + num modele=75
!                 ou 101 à 131 avec n de centre 84 (au lieu de 85)
!         on sort d'une gestion par tableau  car nb de jours > 100
           IDEB=MAX(0,(KSEC1(16)-1))
           IFIN=KSEC1(16)
           IECA=2
           KSEC1(16)= IDEB
           KSEC1(17)= IFIN
           KSEC1(18)= IECA
           RETURN
          ENDIF
!
!         4. cas des  ASSIMILATIONS de 0 a 6 heures (au plus)
!             numero de modele 12 22 74
!
      IF(KSEC1(3).EQ.12.OR.KSEC1(3).EQ.22.OR.                           &
     &        KSEC1(3).EQ.74) THEN
!
       IF(KSEC1(16).LE.6) THEN
                  IDEB=0
                  IFIN=KSEC1(16)
                  IECA=2
                  KSEC1(16)=IDEB
                  KSEC1(17)=IFIN
                  KSEC1(18)=IECA
                  RETURN
       ELSE
!
       WRITE(KULOUT,*) 'PROB ech assimilation ', KSEC1(16)
               RETURN
               ENDIF
       ENDIF
!
!        5. On est dans une prevision
!
!         5. 0  cas courant
! il s agit d un fichier Fullpos nouveau avec echeance precedente
! on fait l impasse sur l echeance 0 heure
          WRITE(KULOUT,*) 'Echeance prec lue dans Fullpos'
                IDEB=KSEC1(19)
                IFIN=KSEC1(16)
                IECA=2
                KSEC1(16)=IDEB
                KSEC1(17)=IFIN
                KSEC1(18)=IECA
          IF(KSEC1(3).EQ.173.OR.KSEC1(3).EQ.174) THEN
!  cas CTPINI avec retro pedalage dans le temps
!             et encore pas a toute echeance KHCTPI= 0/3/6
                KSEC1(16)=KSEC1(16) - KHCTPI
          ENDIF

            RETURN
         ENDSUBROUTINE POCHEC
