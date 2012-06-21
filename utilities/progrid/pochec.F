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
!          autrement traitement par table en dur
!                          ou par lecture fichier DAPECH
!                ATTENTION c'est ce fichier 
!               qui prime sur la table en dur
!
!           si les echeances ne sont pas trouvÅes 
!           on renvoie un message d'erreur mais sans plantage
!           en gardant les valeurs initiales 
!
!           On considere que cette subroutine peut etre appellÅe
!              deux fois pour gerer Tmin et Tmax (emploi de LPASS)
!       Si par hasard plusieurs domaines sont traitÅs ensemble se mÅfier !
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
!------------------------------------------------------------------------------
!     
        IMPLICIT NONE
!	 
        CHARACTER CDOMT*(*)
!                       nom du domaine 
       INTEGER,DIMENSION(37) :: KSEC1
!   	    parameter for GRIB code section 1
        INTEGER :: KULOUT=6
        INTEGER :: KHCTPI
        INTEGER :: NEL,IEOF,J,JJ
        INTEGER :: ILECH=98        
!                    declaration du type tabec
        TYPE TABEC
         CHARACTER(LEN=10)     :: CDOM
         INTEGER               :: IRES
         INTEGER               :: IMOD
         INTEGER               :: INBE
         INTEGER,DIMENSION(31) :: ISEC
        END TYPE TABEC 
!            
       TYPE (TABEC),DIMENSION (120) :: TABECD
!       
       INTEGER,DIMENSION(31) ::ISECA30 = (/
     &   0,6,12,18,24,30,0,0,0,0,0,0,0,
     &   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /)
!     
         INTEGER,DIMENSION(31) ::ISECAL30 = (/
     &  0,3,6,9,12,15,18,21,24,27,30,0,0,0,0,
     & 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /)     
!     
         INTEGER,DIMENSION(31) ::ISECAL36 = (/
     &  0,3,6,9,12,15,18,21,24,27,30,33,36,0,0,
     & 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /)
!
         INTEGER,DIMENSION(31) ::ISECA42 = (/
     &   0,6,12,18,24,30,36,42,0,0,0,0,0,
     &   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /)
!     
         INTEGER,DIMENSION(31) ::ISECAL42 = (/
     &  0,3,6,9,12,15,18,21,24,27,30,33,36,39,42,
     & 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /)     
!
         INTEGER,DIMENSION(31) ::ISECAL48 = (/
     &  0,3,6,9,12,15,18,21,24,27,30,33,36,39,42,
     & 45,48,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /) 
!                   
         INTEGER,DIMENSION(31) ::ISECA72 = (/
     &   0,6,12,18,24,30,36,42,48,54,60,66,72,
     &   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /)
!     
         INTEGER,DIMENSION(31) ::ISECAL72 = (/
     &  0,3,6,9,12,15,18,21,24,27,30,33,36,39,42,
     & 45,48,54,60,66,72,0,0,0,0,0,0,0,0,0,0 /)
!     
         INTEGER,DIMENSION(31) ::ISECA96 = (/
     &   0,6,12,18,24,30,36,42,48,54,60,66,72,
     &   78,84,90,96,0,0,0,0,0,0,0,0,0,0,0,0,0,0 /)
!     
         INTEGER,DIMENSION(31) ::ISECAL96 = (/
     &  0,3,6,9,12,15,18,21,24,27,30,33,36,39,42,
     & 45,48,54,60,66,72,78,84,90,96,0,0,0,0,0,0 /)
!           
!         
       TYPE (TABEC),DIMENSION (120) :: TABECM     
!       
       INTEGER , SAVE :: IDEB=0
       INTEGER , SAVE :: IFIN=0
       INTEGER , SAVE :: IECA=0
       LOGICAL , SAVE :: LPASS=.FALSE.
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
          IF(KSEC1(15).EQ.2.AND.
     & (KSEC1(2).EQ.85.AND.KSEC1(3).EQ.75).OR.
     & (KSEC1(2).EQ.84.AND.(KSEC1(3).GE.101.AND.KSEC1(3).LE.131)))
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
      IF(KSEC1(3).EQ.12.OR.KSEC1(3).EQ.22.OR.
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
         IF(KSEC1(19).NE.0) THEN
! il s agit d un fichier Fullpos nouveau avec echeance precedente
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

!
         ELSE
!
!        5. 1  un fichier existe
!                
      OPEN(UNIT=ILECH,FILE='DAPECH',STATUS='OLD',
     &         FORM='FORMATTED',ERR=500)
! 
      NEL=1
!                Lecture d un fichier d echeance       
         DO
           READ(UNIT=ILECH,FMT='(A10,1X,I2,1X,I3,1X,I2,31(I3))',
     & iostat=ieof) TABECD(NEL)
!     
              IF (ieof /= 0 ) EXIT 
!
           NEL=NEL+1
         ENDDO
!         
         CLOSE(UNIT=ILECH)
!         
               TABECM=TABECD
!              
        WRITE(KULOUT,*) 'fichier DAPECH existant'
                GOTO 520
!               
500      CONTINUE
!
!         5.2 Initialisation par un tableau en dur
! 
       WRITE(KULOUT,*) '*** Calcul des echeances SANS fichier'
!
       TABECM(1)=TABEC('ATOUR10',0,211,17,ISECA96)
       TABECM(2)=TABEC('ATOUR10',0,212,17,ISECA96)
       TABECM(3)=TABEC('GLOB25',0,211,17,ISECA96)
       TABECM(4)=TABEC('GLOB25',0,212,17,ISECA96) 
       TABECM(5)=TABEC('GLOB15',0,211,17,ISECA96)
       TABECM(6)=TABEC('GLOB15',0,212,17,ISECA96) 
       TABECM(7)=TABEC('EURAT5',0,211,25,ISECAL96)
       TABECM(8)=TABEC('EURAT5',0,212,25,ISECAL96)                    
       TABECM(9)=TABEC('EUROC25',0,211,25,ISECAL96)
       TABECM(10)=TABEC('EUROC25',0,212,25,ISECAL96)
       TABECM(11)=TABEC('ATOUR10',6,211,8,ISECA42)
       TABECM(12)=TABEC('ATOUR10',6,212,8,ISECA42)
       TABECM(13)=TABEC('GLOB25',6,211,8,ISECA42)
       TABECM(14)=TABEC('GLOB25',6,212,8,ISECA42) 
       TABECM(15)=TABEC('GLOB15',6,211,8,ISECA42)
       TABECM(16)=TABEC('GLOB15',6,212,8,ISECA42) 
       TABECM(17)=TABEC('EURAT5',6,211,15,ISECAL42)
       TABECM(18)=TABEC('EURAT5',6,212,15,ISECAL42)                    
       TABECM(19)=TABEC('EUROC25',6,211,15,ISECAL42)
       TABECM(20)=TABEC('EUROC25',6,212,15,ISECAL42)
       TABECM(21)=TABEC('ATOUR10',12,211,13,ISECA72)
       TABECM(22)=TABEC('ATOUR10',12,212,13,ISECA72)
       TABECM(23)=TABEC('GLOB25',12,211,13,ISECA72)
       TABECM(24)=TABEC('GLOB25',12,212,13,ISECA72) 
       TABECM(25)=TABEC('GLOB15',12,211,13,ISECA72)
       TABECM(26)=TABEC('GLOB15',12,212,13,ISECA72) 
       TABECM(27)=TABEC('EURAT5',12,211,21,ISECAL72)
       TABECM(28)=TABEC('EURAT5',12,212,21,ISECAL72)                    
       TABECM(29)=TABEC('EUROC25',12,211,21,ISECAL72)
       TABECM(30)=TABEC('EUROC25',12,212,21,ISECAL72)
       TABECM(31)=TABEC('ATOUR10',18,211,6,ISECA30)
       TABECM(32)=TABEC('ATOUR10',18,212,6,ISECA30)
       TABECM(33)=TABEC('GLOB25',18,211,6,ISECA30)
       TABECM(34)=TABEC('GLOB25',18,212,6,ISECA30) 
       TABECM(35)=TABEC('GLOB15',18,211,6,ISECA30)
       TABECM(36)=TABEC('GLOB15',18,212,6,ISECA30) 
       TABECM(37)=TABEC('EURAT5',18,211,11,ISECAL30)
       TABECM(38)=TABEC('EURAT5',18,212,11,ISECAL30)                    
       TABECM(39)=TABEC('EUROC25',18,211,11,ISECAL30)
       TABECM(40)=TABEC('EUROC25',18,212,11,ISECAL30)
       TABECM(41)=TABEC('REUNION05',0,73,21,ISECAL72)
       TABECM(42)=TABEC('OCINDIEN15',0,73,13,ISECA72)
       TABECM(43)=TABEC('GLOB25',0,73,13,ISECA72)
       TABECM(44)=TABEC('FRANX01',0,177,17,ISECAL48)
       TABECM(45)=TABEC('FRANX01',0,23,17,ISECAL48)
       TABECM(46)=TABEC('FRANX01',6,177,15,ISECAL42)
       TABECM(47)=TABEC('FRANX01',6,23,15,ISECAL42)
       TABECM(48)=TABEC('FRANX01',12,177,13,ISECAL36)
       TABECM(49)=TABEC('FRANX01',12,23,13,ISECAL36)
       TABECM(50)=TABEC('FRANX01',18,177,11,ISECAL30)
       TABECM(51)=TABEC('FRANX01',18,23,11,ISECAL30) 
       TABECM(52)=TABEC('KOSOVO',0,177,17,ISECAL48)
       TABECM(53)=TABEC('KOSOVO',12,177,17,ISECAL48)
       NEL=53             
!
520    CONTINUE
!      
!       5.2  TRAITEMENT par comparaison a un des 2 tableaux 
!
             DO J=1,NEL
              IF (CDOMT.EQ.TABECM(J)%CDOM.AND.
     &         KSEC1(13).EQ.TABECM(J)%IRES.AND.
     &         KSEC1(3).EQ.TABECM(J)%IMOD) THEN
!             on a trouve la reference il faut determiner l echeance
              DO JJ=1,TABECM(J)%INBE
               IF(KSEC1(16).EQ.TABECM(J)%ISEC(JJ) ) THEN
!               echeance trouvee
                IDEB= TABECM(J)%ISEC(JJ-1)
                IFIN= TABECM(J)%ISEC(JJ)
                IECA= 2
                KSEC1(16)=IDEB
                KSEC1(17)=IFIN
                KSEC1(18)=IECA
                RETURN
                ENDIF
               ENDDO
               WRITE(KULOUT,*) 'PROB ech recue ',
     &         KSEC1(16),  ' et  connues ',TABECM(J)%ISEC
               RETURN
             ENDIF   
!                                                       
         ENDDO
            WRITE(KULOUT,*) '** PROB echances  pour ',
     &      CDOMT,KSEC1(3),KSEC1(13),' ech ',KSEC1(16)
!
         ENDIF
            RETURN
         END
