MODULE QACOST

#include "tsmbkind.h"

USE QAPABL


IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!**** CD QACOST  :   COEFFICIENTS POUR LA MODELISATION STATISTIQUE
!**** ---------
!**** AUTEURS : YD 08/89, JH 02/90, PM 06/92 , VC 08/92,08/94, FT 05/94
!****-------------------------------------------------------------------
!  PARAMETRES DEVANT ETRE INITIALISES POUR CHAQUE POINT D'ANALYSE A
!  PARTIR DES VALEURS DE "QACOSS" VIA LA ROUTINE "CAINSU".
!  LA DEFINITION DES VARIABLES EST DANS LE COMDECK "QACOSS"
!-----------------------------------------------------------------------
REAL_B :: QPOHZ(0:JPNIV,JPTASM)
REAL_B :: QPOHUR(0:JPNIV,JPTASM)
REAL_B :: QPOHUD(0:JPNIV,JPTASM)
REAL_B :: QPOSST(JPTASM)
REAL_B :: QRMU(0:JPNIV,JPTASM)
REAL_B :: QRNU(0:JPNIV,JPTASM)
REAL_B :: QPOHHU(0:JPNIV,JPTASM)
REAL_B :: QPOVZ(0:JPNIV,JPTASM)
REAL_B :: QPOVH(0:JPNIV,JPTASM)
!****-------------------------------------------------------------------
END MODULE QACOST
