SUBROUTINE CAVODK
!****-------------------------------------------------------------------
!**** DK CAVODK : Controle de qualite des observations
!****    ------
!****  Auteurs :      Ph.Caille 02/92, VC 07/93
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NTASKS   ,LMLTSK
USE QABOIT   , ONLY : MBOXK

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
!*** Sous-programmes aval : CARATK - CAPPOK
!*** --------------------   TSKSTART - TSKWAIT
!***
!*** COMMON utilises      : YOMCT0 pour NTASK
!*** ---------------
!*** Algorithme : - CARATK initialise les commons QADOR1 et QADOR2 (CD QADORE)
!*** ----------     qui contiennent les parametres pour CANEVA
!***              - appel eventuellement multitache de CAPPOK qui gere le
!***                multitache de CARNAK a l'aide de MBOXK du common QABOIT
!***                (CARNAK effectue les analyses par appel a CANEVA)
!****-------------------------------------------------------------------
#endif

IMPLICIT NONE



INTEGER_M :: ITSKRS(3,NTASKS)

EXTERNAL CAPPOK

!     LOCAL INTEGER SCALARS
INTEGER_M :: J


!**---------------------------------------------------------------------
!**  - 1 -  INITIALISATIONS DIVERSES
!**         ------------------------
!**

MBOXK = 0
CALL CARATK

!**---------------------------------------------------------------------
!**  - 2 -  CONTROLE DE QUALITE
!**         -------------------
!**

IF ( LMLTSK ) THEN
  DO J = 1,NTASKS-1
    ITSKRS(1,J) = 3
    ITSKRS(3,J) = J
#ifdef SX4
    CALL PTFORK(ITSKRS(2,J),ITSKRS(3,J), CAPPOK)
#else
    CALL TSKSTART(ITSKRS(1,J), CAPPOK)
#endif
  ENDDO
  CALL CAPPOK
  DO J = 1,NTASKS-1
    CALL TSKWAIT(ITSKRS(1,J))
  ENDDO
ELSE
  CALL CAPPOK
ENDIF

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CAVODK
