      MODULE QACOST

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
      REAL QPOHZ(0:JPNIV,JPTASM) 
      REAL QPOHUR(0:JPNIV,JPTASM) 
      REAL QPOHUD(0:JPNIV,JPTASM) 
      REAL QPOSST(JPTASM) 
      REAL QRMU(0:JPNIV,JPTASM) 
      REAL QRNU(0:JPNIV,JPTASM) 
      REAL QPOHHU(0:JPNIV,JPTASM) 
      REAL QPOVZ(0:JPNIV,JPTASM) 
      REAL QPOVH(0:JPNIV,JPTASM) 
!****-------------------------------------------------------------------
      END MODULE QACOST
