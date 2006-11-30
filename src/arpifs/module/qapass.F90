MODULE QAPASS

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!**** ------------------------------------------------------------------
!**** CD QAPASS : DEFINITION DES DIMENSIONS DES TABLEAUX STATISTIQUES
!**** ---------
!**** AUTEURS   : MCP ET JH 12/89; VC 04/94
!**** ------------------------------------------------------------------
! JPNVS : NOMBRE DE NIVEAUX PRESSION OU SONT DEFINIS LES PARAMETRES STATISTIQUES
! JPNBGU : NOMBRE DE GUESS POSSIBLES
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: JPNVS=19
INTEGER(KIND=JPIM), PARAMETER :: JPBLS=8
INTEGER(KIND=JPIM), PARAMETER :: JPNBGU=6
!***  --------------------------------------qapass----------------------
END MODULE QAPASS
