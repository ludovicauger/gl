SUBROUTINE CARTOI
!****----------------------------------------------------------------
!**** DK CARTOI : Initialisation de QADOCK
!****    ------
!**** Auteurs   : J.Hoffman 04/90, P.Caille 01/93, VC 06/93
!****----------------------------------------------------------------
!** But : initialisations des parametres de recherche geographique
!** ---   pour les besoins de l'analyse en  general, par opposition
!**       au controle des observations qui utilise le s/p CARATK
!**
!** Sequence d'appel     : CALL CARTOI
!** ----------------
!** Arguments d'entree   : neant
!** ------------------
!** Arguments de sortie  : tout se passe dans le COMMON QADOCK
!** -------------------
!** Sous-programme amont : CAN1
!** --------------------
!** Sous-programmes aval : ABORT
!** --------------------
!** COMMON utilises      : YOMLUN
!** ---------------
!** Algorithme :
!** ----------
!****----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP
USE YOMLUN   , ONLY : NULOUT
USE QAPREX   , ONLY : NAPS     ,NATT     ,NAUV     ,NAHU     ,&
 & NAT2     ,NAH2     ,NAV1     ,NASN     ,NAST  
USE QADOCK   , ONLY : NMXGBA   ,NMXGQA   ,QDSTRA   ,QDSTVA   ,MINMA

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JP10

PARAMETER (JP10=10)
REAL(KIND=JPRB)       , DIMENSION(JP10)  :: ZDSTRA=(/&
 & 1000000._JPRB, 1000000._JPRB, 1000000._JPRB, 1000000._JPRB, 1200000._JPRB,&
 & 1200000._JPRB, 1000000._JPRB,       0.0_JPRB,       0.0_JPRB,       0.0_JPRB/)  
REAL(KIND=JPRB)       , DIMENSION(JP10)  :: ZDSTVA=(/&
 & 10000._JPRB, 10000._JPRB, 10000._JPRB, 10000._JPRB, 10000._JPRB,&
 & 10000._JPRB, 10000._JPRB,     0.0_JPRB,     0.0_JPRB,     0.0_JPRB/)  
INTEGER(KIND=JPIM)    , DIMENSION(JP10)  :: IMXGBA=(/&
 & 950,1000, 800, 800, 800, 800, 800, 0, 0, 0/)  
INTEGER(KIND=JPIM)    , DIMENSION(JP10)  :: IMXGQA=(/&
 & 10,  30,  10,  10,   6,   6,   5, 0, 0, 0/)  

INTEGER(KIND=JPIM) :: JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

! IMXGBA : nombre max. d'obs. par type pour la selection geographique
! IMXGQA : nombre max. d'obs. par type par secteur de recherche
! ZDSTRA : distance horizontale maximale de selection (en m)
! ZDSTVA : distance verticale maximale de selection (en Pa)

!**---------------------------------------------------------------------
!**  - 1 -  TEST DE COHERENCE ENTRE DATA ET JPNOTP
!**         --------------------------------------
!**

IF (LHOOK) CALL DR_HOOK('CARTOI',0,ZHOOK_HANDLE)
IF ( JPNOTP  /=  JP10 ) THEN
  WRITE (NULOUT,1001) JPNOTP
  CALL ABOR1(' CARTOI / jpnotp ')
ENDIF

!**---------------------------------------------------------------------
!**  - 2 -  INITIALISATION DU COMMON QADOCK.
!**         -------------------------------
!**

DO JJ = 1 , JPNOTP
  NMXGBA(JJ) = IMXGBA(JJ)
  NMXGQA(JJ) = IMXGQA(JJ)
  QDSTRA(JJ) = ZDSTRA(JJ)
  QDSTVA(JJ) = LOG(ZDSTVA(JJ)+1.0_JPRB)
ENDDO

MINMA(NAPS) = 30
MINMA(NATT) =  5
MINMA(NAUV) =  5
MINMA(NAHU) = 15
MINMA(NAT2) = 15
MINMA(NAH2) = 15
MINMA(NAV1) = 15
MINMA(NASN) = 15
MINMA(NAST) = 40

!**---------------------------------------------------------------------
1001 FORMAT(' *** probleme PARAMETER dans CARTOI *** ',/,&
 & ' on attend JPNOTP  = 10 et JPNOTP  vaut ',I2 )  
!**---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARTOI',1,ZHOOK_HANDLE)
END SUBROUTINE CARTOI
