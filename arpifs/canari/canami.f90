      SUBROUTINE CANAMI
!****------------------------------------------------------------------------
!****  DK CANAMI : choix des predictands et des predicteurs
!****     ------
!****  Auteur    : CB 03/90, PM 05/92, VC 92,93,08/94, FT 04/94, DG 03/94
!****------------------------------------------------------------------------
!**   ROUTINES APPELANTES: - CANARI -  APPEL: CALL CANAMI
!**   ENTREES:
!**            - EXPLICITE - NAMELIST NAMPRE
!**            - IMPLICITE - COMMONS  QAPAVU YOMVNMB QACTEX YOMPHY QAPADO
!**   SORTIES: - QAPREX -
!**                        NPREK  : CODE VARIABLES PREDICTEURS par "checking"
!**                        NBPREK : NOMBRE DE PREDICTEURS par "checking"
!**                        NPREA  : CODE VARIABLES PREDICTEURS par analyse
!**                        NBPREA : NOMBRE DE PREDICTEURS par analyse
!**   COMMONS:
!**            - QAPADO - VALEURS DONNEES MANQUANTES.
!**            - QAPAVU - DIMENSIONS ET INDICES RELATIFS A *QAVARA*.
!**            - QAPREX - PREDICTEURS RETENUS
!**            - PARDIMO - dimension pour *YOMNUMBR*
!**            - YOMVNMB - liste des codes de predicteurs.
!**            - QACTEX - cles de controle de l'analyse
!**            - YOMPHY - cles de controle de la physique
!**   NAMELIST:
!**            - NAMPRE liste des predicteurs demandes pour les controles
!**                     et les differentes analyses
!**   EXTERNES:
!**            - ABORT  - ROUTINE SYSTEME D'ARRET D'EXECUTION.
!**            - CAVEGI - INITIALISATION DE QACVEG/NACVEG (ISBA)
!**   METHODE:
!**            - definition des predicteurs possibles
!**            - lecture de *NAMPRE* definissant les predicteurs souhaites
!**            - definition par *CAPREDI* des predicteurs utilisables.
!****------------------------------------------------------------------------

      USE QACTEX   , ONLY : LAEICS
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMANCS  , ONLY : NMDI
      USE YOMLUN   , ONLY : NULNAM
      USE QAPAVU   , ONLY : JPNINV   ,JPPXZ    ,JPPXT    ,JPPXDZ   ,
     &            JPPXHU   ,JPPXST   ,JPPXSN
      USE QAPREX   , ONLY : JPNPRE   ,JPCHEK   ,JPANAL   ,NJPP     ,
     &            NPREK    ,NBPREK   ,NPREA    ,NBPREA   ,NKZV     ,
     &            NKTT     ,NKHU     ,NKDZ     ,NKST     ,NKSN     ,
     &            NAPS     ,NATT     ,NAUV     ,NAHU     ,NAT2     ,
     &            NAH2     ,NAV1     ,NASN     ,NAST

      IMPLICIT LOGICAL (L)


!     IPRPx : CODE PREDICTEURS POSSIBLES.
!     IPRSx : CODE PREDICTEURS SOUHAITES PUIS SELECTIONNES.

      INTEGER IPRPK(JPNPRE,JPCHEK), INBK(JPCHEK)
      INTEGER IPRPA(JPNPRE,JPANAL), INBA(JPANAL)

#include "nampre.h"

!**--------------------------------------------------------------------------
!**       1. DEFINITION DES PREDICTANDS ET DES PREDICTEURS ENVISAGEABLES.
!**          -----------------------------------------------------------
!**

      INBK = 0
      INBA = 0

      NKZV = 1
      NKTT = 2
      NKHU = 3
      NKDZ = 4
      NKST = 5
      NKSN = 6

      NAPS = 1
      NATT = 2
      NAUV = 3
      NAHU = 4
      NAT2 = 5
      NAH2 = 6
      NAV1 = 7
      NASN = 8
      NAST = 9

      IPRPK(1,NKZV) = NVNUMB( 1)
      IPRPK(2,NKZV) = NVNUMB( 2)
      IPRPK(3,NKZV) = NVNUMB( 3)
      IPRPK(4,NKZV) = NVNUMB(56)
      IPRPK(5,NKZV) = NVNUMB(57)
      INBK(NKZV) = 5

      IPRPK(1,NKTT) = NVNUMB( 8)
      IPRPK(2,NKTT) = NVNUMB(10)
      INBK(NKTT) = 2

      IPRPK(1,NKHU) = NVNUMB( 5)
      IPRPK(2,NKHU) = NVNUMB( 6)
      IPRPK(3,NKHU) = NVNUMB( 7)
      INBK(NKHU) = 3

      IPRPK(1,NKDZ) = NVNUMB( 3)
      IPRPK(2,NKDZ) = NVNUMB( 4)
      IPRPK(3,NKDZ) = NVNUMB( 8)
      INBK(NKDZ) = 3

      IPRPK(1,NKST) = NVNUMB(12)
      INBK(NKST) = 1

      IPRPK(1,NKSN) = NVNUMB(34)
      IPRPK(2,NKSN) = NVNUMB(46)
      INBK(NKSN) = 2

      IPRPA(1,NAPS) = NVNUMB( 1)
      IPRPA(2,NAPS) = NVNUMB( 2)
      IPRPA(3,NAPS) = NVNUMB( 3)
      IPRPA(4,NAPS) = NVNUMB( 4)
      IPRPA(5,NAPS) = NVNUMB( 8)
      IPRPA(6,NAPS) = NVNUMB(10)
      IPRPA(7,NAPS) = NVNUMB(54)
      IPRPA(8,NAPS) = NVNUMB(55)
      IPRPA(9,NAPS) = NVNUMB(56)
      IPRPA(10,NAPS)= NVNUMB(57)
      INBA(NAPS) = 10

      IPRPA(1,NATT) = NVNUMB( 1)
      IPRPA(2,NATT) = NVNUMB( 2)
      IPRPA(3,NATT) = NVNUMB( 3)
      IPRPA(4,NATT) = NVNUMB( 4)
      IPRPA(5,NATT) = NVNUMB( 8)
      IPRPA(6,NATT) = NVNUMB(10)
      IPRPA(7,NATT) = NVNUMB(50)
      IPRPA(8,NATT) = NVNUMB(51)
      IPRPA(9,NATT) = NVNUMB(54)
      IPRPA(10,NATT)= NVNUMB(55)
      IPRPA(11,NATT)= NVNUMB(56)
      IPRPA(12,NATT)= NVNUMB(57)
      INBA(NATT) = 12

      INBA(NAUV) = 0

      IPRPA(1,NAHU) = NVNUMB( 5)
      IPRPA(2,NAHU) = NVNUMB( 6)
      IPRPA(3,NAHU) = NVNUMB( 7)
      IPRPA(4,NAHU) = NVNUMB( 8)
      IPRPA(5,NAHU) = NVNUMB( 9)
      IPRPA(6,NAHU) = NVNUMB(10)
      IPRPA(7,NAHU) = NVNUMB(11)
      IPRPA(8,NAHU) = NVNUMB(12)
      IPRPA(9,NAHU) = NVNUMB(42)
      IPRPA(10,NAHU)= NVNUMB(43)
      IPRPA(11,NAHU)= NVNUMB(44)
      IPRPA(12,NAHU)= NVNUMB(50)
      IPRPA(13,NAHU)= NVNUMB(58)
      INBA(NAHU) = 13

      IPRPA(1,NAT2) = NVNUMB( 8)
      IPRPA(2,NAT2) = NVNUMB(10)
      INBA(NAT2) = 2

      IPRPA(1,NAH2) = NVNUMB( 5)
      IPRPA(2,NAH2) = NVNUMB( 7)
      IPRPA(3,NAH2) = NVNUMB( 9)
      IPRPA(4,NAH2) = NVNUMB(11)
      IPRPA(5,NAH2) = NVNUMB(58)
      INBA(NAH2) = 5

      IPRPA(1,NAV1) = NVNUMB( 1)
      IPRPA(2,NAV1) = NVNUMB( 2)
      IPRPA(3,NAV1) = NVNUMB(56)
      IPRPA(4,NAV1) = NVNUMB(57)
      INBA(NAV1) = 4

      IPRPA(1,NASN) = NVNUMB(10)
      IPRPA(2,NASN) = NVNUMB(34)
      IPRPA(3,NASN) = NVNUMB(46)
      INBA(NASN) = 3

      IPRPA(1,NAST) = NVNUMB(12)
      INBA(NAST) = 1

!**--------------------------------------------------------------------------
!**       2. SELECTION DES PREDICTEURS.
!**          -------------------------
!**

      DO JJ = 1 , JPCHEK
        IF (INBK(JJ) .GT. JPNPRE) CALL ABOR1('CANAMI inconsistant')
      ENDDO

      IPRSK = NMDI

      DO JJ = 1 , JPANAL
        IF (INBA(JJ) .GT. JPNPRE) CALL ABOR1('CANAMI inconsistant')
      ENDDO

      IPRSA = NMDI

      CALL POSNAM(NULNAM,'NAMPRE')
      READ (NULNAM,NAMPRE, ERR=310, END=390)

      NJPP(NKZV) = JPPXZ
      NJPP(NKTT) = JPPXT
      NJPP(NKHU) = JPPXHU
      NJPP(NKDZ) = JPPXDZ
      NJPP(NKST) = JPPXST
      NJPP(NKSN) = JPPXSN

      DO JJ = 1 , JPCHEK
        CALL CAPREDI(IPRSK(1,JJ), IPRPK(1,JJ), INBK(JJ),
     &               NBPREK(JJ), NPREK(1,JJ))
      ENDDO

      DO JJ = 1 , JPANAL
        CALL CAPREDI(IPRSA(1,JJ), IPRPA(1,JJ), INBA(JJ),
     &               NBPREA(JJ), NPREA(1,JJ))
      ENDDO

!**--------------------------------------------------------------------------
!**       3. INITIALISATIONS POUR L'ANALYSE DE SURFACE , SORTIE.
!**          ---------------------------------------------------
!**

      IF (LAEICS) CALL CAVEGI

!**--------------------------------------------------------------------------
      RETURN
 310  CONTINUE
      CALL ABOR1 (' ROUTINE *CANAMI*: ERREUR LECTURE ')
 390  CONTINUE
      CALL ABOR1 (' ROUTINE *CANAMI*: FIN DE FICHIER SUR *NULNAM* ')
      END SUBROUTINE CANAMI
