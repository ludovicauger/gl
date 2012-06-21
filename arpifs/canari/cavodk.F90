SUBROUTINE CAVODK
!****-------------------------------------------------------------------
!****   CAVODK : Controle de qualite des observations
!****   ------
!****   auteur : Ph.Caille 02/92
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT
USE YOMDB    , ONLY : ROBHDR   ,MOBHDR   ,ROBODY   ,MOBODY   ,MLNKH2B  ,&
                     &MDBLON   ,MDBLAT   ,MDBTLA   ,MDBOTP   ,MDBVNM   ,&
                     &MDBFLG   ,MDBPRL   ,MDBRBPIO ,MDBFGE   ,MDBOMF   ,&
                     &MDBRBOE  ,MDBOER   ,MDBRER   ,MDBFGC2
USE YOMCOCTP , ONLY : NSATEM


#ifdef DOC
!*** But : controle de la qualite des observations
!*** ---
!*** Sequence d'appel     : CALL CAVODK
!*** ----------------
!*** Arguments d'entree   : neant
!*** ------------------
!*** Arguments de sortie  : neant
!*** -------------------
!*** Sous-programme amont : CANARI
!*** --------------------
!*** Sous-programmes aval : CARATK - CARNAK - GETDB - PUTDB
!*** --------------------
!*** COMMON utilises      : YOMDIMO - YOMDB
!*** ---------------
!*** Algorithme : - CARATK initialise les commons QADOR1 et QADOR2 (ds QADORE)
!*** ----------     qui contiennent les parametres pour CANEVA
!***              - mise en memoire des obs que l'on veut controler
!***              - CARNAK effectue les analyses par appel a CANEVA
!***              - mise a jour des flags des obs controlees
!****-------------------------------------------------------------------
#endif

IMPLICIT NONE

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPOB1,JPOB2,JPOB3

PARAMETER ( JPOB1 = 3 , JPOB2 = 2 , JPOB3 = 8 )

! ces parametres servent a definir la 2eme dimension des tableaux qui contiendront
! les informations relatives aux parametres dont on aura besoin dans CARNAK
!   pour ZOBHDR: latitude transformee TLA, latitude LAT et longitude LON;
!   pour IOBODY: numero de variable VNM, flag d'analyse FLG;
!   pour ZOBODY: FGE, RBPIO, PRL, RBOE, OER, RER, OMF, FGC2.

REAL_B,ALLOCATABLE :: ZOBHDR(:,:),ZOBODY(:,:)

INTEGER_M,ALLOCATABLE :: ILNKH2B(:),IOBODY(:,:)

INTEGER_M :: ITYP(NOBTOT)
INTEGER_M :: INDSIZ(3)
!     LOCAL INTEGER SCALARS
INTEGER_M :: IRET,INFO,IPRE,IWAG,JOBS

!     LOCAL REAL SCALARS
REAL_B :: ZINFO 

!**---------------------------------------------------------------------
!**  - 1 -  INITIALISATIONS DIVERSES
!**         ------------------------

CALL CARATK

!**---------------------------------------------------------------------
!**  - 2 -  RECUPERATION DES OBS DE MON PROCESSEUR
!**         --------------------------------------

CALL GETDB('CAVODK', 0, IRET, INFO, 0, ZINFO, 0, -1, -1, -1, -1, -1)

INDSIZ(1)=NOBTOT
INDSIZ(2)=SIZE(MOBODY,1)
INDSIZ(3)=NOBTOT+1

ALLOCATE(ILNKH2B(INDSIZ(3)))
ALLOCATE(ZOBHDR(INDSIZ(1),JPOB1))
ALLOCATE(IOBODY(INDSIZ(2),JPOB2))
ALLOCATE(ZOBODY(INDSIZ(2),JPOB3))

ILNKH2B(:)=MLNKH2B(:)
ZOBHDR(:,1)=ROBHDR(1:INDSIZ(1),MDBTLA)
ZOBHDR(:,2)=ROBHDR(1:INDSIZ(1),MDBLAT)
ZOBHDR(:,3)=ROBHDR(1:INDSIZ(1),MDBLON)
IOBODY(:,1)=MOBODY(:,MDBVNM)
IOBODY(:,2)=MOBODY(:,MDBFLG)
ZOBODY(:,1)=ROBODY(:,MDBFGE)
ZOBODY(:,2)=ROBODY(:,MDBRBPIO)
ZOBODY(:,3)=ROBODY(:,MDBPRL)
ZOBODY(:,4)=ROBODY(:,MDBRBOE)
ZOBODY(:,5)=ROBODY(:,MDBOER)
ZOBODY(:,6)=ROBODY(:,MDBRER)
ZOBODY(:,7)=ROBODY(:,MDBOMF)
ZOBODY(:,8)=ROBODY(:,MDBFGC2)

IPRE=0
DO JOBS = 1 , NOBTOT
  IWAG=ILNKH2B(JOBS+1)-ILNKH2B(JOBS)
  IF (MOBHDR(JOBS,MDBOTP) == NSATEM ) IWAG=IWAG*2
  IPRE=MAX(IPRE,IWAG)
  ITYP(JOBS)=MOBHDR(JOBS,MDBOTP)
ENDDO
  
CALL PUTDB('CAVODK', 0, IRET, INFO, 0, ZINFO, 0)

!**---------------------------------------------------------------------
!**  - 3 - CONTROLE DE QUALITE
!**        -------------------

CALL CARNAK(ILNKH2B,ZOBHDR,IOBODY,ZOBODY,JPOB1,JPOB2,JPOB3,INDSIZ,IPRE,ITYP)

DEALLOCATE(ILNKH2B)
DEALLOCATE(ZOBHDR)

!**---------------------------------------------------------------------
!**  - 4 - MISE A JOUR BASE DE DONNEES
!**        ---------------------------

CALL GETDB('CAVODK', 1, IRET, INFO, 0, ZINFO, 0, -1, -1, -1, -1, -1)

ROBODY(:,MDBFGC2)=ZOBODY(:,8)
MOBODY(:,MDBFLG)=IOBODY(:,2)

CALL PUTDB('CAVODK', 1, IRET, INFO, 0, ZINFO, 0)

DEALLOCATE(IOBODY)
DEALLOCATE(ZOBODY)

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CAVODK
