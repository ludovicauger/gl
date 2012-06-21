SUBROUTINE CALIFE(KREP1,KREP2)
!****---------------------------------------------------------------------------
!****   CALIFE : GESTION DE L'EBAUCHE ET INITIALISATION DES STATISTIQUES.
!****   ------
!****  Auteurs : YD 11/89, JH 04/90, AAD 93, VC 04/94, FT 10/95
!****---------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : MYPROC   ,NSTRIN
USE YOMLUN   , ONLY : NULASE
USE QAPASS   , ONLY : JPNBGU
USE QACTEX   , ONLY : LAESTU   ,LAESTA

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KREP1, KREP2

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGUESS, IREP


#ifdef DOC
!*  
!*    BUT : verification du guess trouve par rapport a celui demande en namelist
!*    ---   initialisations d'elements du modele statistique : portees, coefs.
!*          divers et ecart-types pour PHI et Hu. Ces initialisations dependent
!*          de l'echeance du guess IGUESS et de l'utilisation selon LAESTU
!*          d'ecart-type autres que ceux en DATA (assimilation des stats)
!*          A la fin de CALIFE, les commons QACOSS et QASSET sont remplis.
!*  
!*    ROUTINE APPELANTE : CANARI
!*    -----------------
!*  
!*    SOUS-PROGRAMMES APPELES :
!*    -----------------------
!*        - CAISSE : initialisation assimilee des ecart-types de PHI et Hu.
!*        - CANIFE : ecriture sur fichier des ecart-types d'erreur de PHI et Hu.
!*  
!*    COMMON utilises : QAPASS pour JPNBGU
!*    ---------------   QACTEX pour LAESTU et LAESTA
!*------------------------------------------------------------------------------
#endif

!**-----------------------------------------------------------------------------
!**   1.    Test de compatibilite du guess lu.
!**         ---------------------------------

IGUESS = JPNBGU
IF (MYPROC <= NSTRIN) CALL CAGADE (IGUESS)

!**-----------------------------------------------------------------------------
!**   2.    Initialisations.
!**         ---------------

CALL CANAPE
CALL CABANE

!**-----------------------------------------------------------------------------
!**   3.    Assimilation des ecart-types.
!**         ----------------------------

!  Utilisation des statistiques assimilees si c'est demande et si le guess n'est
!  pas une climatologie, utilisation de valeurs tabulees ("climatologie" pour
!  ecart-types) sinon.

IF ( LAESTU ) THEN
  IF (IGUESS < JPNBGU) THEN
    IF (KREP1 /= 1) CALL CAOHIS (.FALSE.,KREP1)
    IF (KREP1 == 1) THEN
      IF (LMESSP) THEN
        CALL CAISSEDM (IGUESS)
      ELSE
        CALL CAISSESM (IGUESS)
      ENDIF
!     IF (MYPROC <= NSTRIN) CALL FAIRME (IREP,NULASE,'UNKNOWN')
    ENDIF
  ENDIF
ENDIF
!  Sauvegarde des ecart-types d'erreur du guess
IF ( LAESTA ) THEN
  IF (KREP2 /= 1) CALL CAOHIS (.TRUE.,KREP2)
  IF (KREP2 == 1) THEN
    IF (LMESSP) THEN
      CALL CANIFEDM
    ELSE
      CALL CANIFESM
    ENDIF
  ENDIF
ENDIF

!**-----------------------------------------------------------------------------
RETURN
END SUBROUTINE CALIFE
