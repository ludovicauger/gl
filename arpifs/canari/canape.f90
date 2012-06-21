SUBROUTINE CANAPE
!****------------------------------------------------------------------------
!**** DK CANAPE : DEFINITION DU MODELE STATISTIQUE
!****    ------
!**** Auteurs : VC 04/94, FT 05/94
!****------------------------------------------------------------------------
!  BUT : INITIALISATION DES DIFFERENTS COEFFICIENTS POUR LA DEFINITION DU
!  ---   MODELE STATISTIQUE :
!            - PORTEES HORIZONTALES ET VERTICALES,
!            - ECART-TYPES,
!            - NIVEAUX PRESSIONS DE REFERENCE.

!  ROUTINE APPELANTE :    *CALIFE*
!  -----------------

!  SOUS-PROGRAMMES APPELES :   aucun
!  -----------------------

!  ARGUMENTS D'ENTREE :  aucun
!  ------------------

!  ARGUMENTS DE SORTIE :
!  -------------------
!     Explicite : aucun

!     Implicite : - QAREF : tableau REF_STAT
!****------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF
USE YOMCST   , ONLY : ROMEGA   ,RG       ,RD
USE YOMLUN   , ONLY : NULOUT
USE QAPASS   , ONLY : JPNVS
USE QAREF    , ONLY : REF_STAT ,REF_SST

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: JI, JJ



!**--------------------------------------------------------------------------
!**  - 1 - Initialisation des valeurs de reference.
!**        ---------------------------------------
!**

REF_STAT( 1,1) = 100000._JPRB
REF_STAT( 2,1) =  95000._JPRB
REF_STAT( 3,1) =  90000._JPRB
REF_STAT( 4,1) =  85000._JPRB
REF_STAT( 5,1) =  80000._JPRB
REF_STAT( 6,1) =  70000._JPRB
REF_STAT( 7,1) =  60000._JPRB
REF_STAT( 8,1) =  50000._JPRB
REF_STAT( 9,1) =  40000._JPRB
REF_STAT(10,1) =  30000._JPRB
REF_STAT(11,1) =  25000._JPRB
REF_STAT(12,1) =  20000._JPRB
REF_STAT(13,1) =  15000._JPRB
REF_STAT(14,1) =  10000._JPRB
REF_STAT(15,1) =   7000._JPRB
REF_STAT(16,1) =   5000._JPRB
REF_STAT(17,1) =   3000._JPRB
REF_STAT(18,1) =   2000._JPRB
REF_STAT(19,1) =   1000._JPRB

REF_STAT( 1,2) =  8.00_JPRB
REF_STAT( 2,2) =  8.20_JPRB
REF_STAT( 3,2) =  8.60_JPRB
REF_STAT( 4,2) =  9.00_JPRB
REF_STAT( 5,2) =  9.40_JPRB
REF_STAT( 6,2) =  9.90_JPRB
REF_STAT( 7,2) = 11.50_JPRB
REF_STAT( 8,2) = 12.80_JPRB
REF_STAT( 9,2) = 14.40_JPRB
REF_STAT(10,2) = 16.40_JPRB
REF_STAT(11,2) = 17.70_JPRB
REF_STAT(12,2) = 19.20_JPRB
REF_STAT(13,2) = 22.60_JPRB
REF_STAT(14,2) = 25.00_JPRB
REF_STAT(15,2) = 27.40_JPRB
REF_STAT(16,2) = 30.00_JPRB
REF_STAT(17,2) = 33.00_JPRB
REF_STAT(18,2) = 35.50_JPRB
REF_STAT(19,2) = 40.00_JPRB

REF_STAT( 1,3) =  1.90_JPRB
REF_STAT( 2,3) =  1.80_JPRB
REF_STAT( 3,3) =  1.70_JPRB
REF_STAT( 4,3) =  1.60_JPRB
REF_STAT( 5,3) =  1.50_JPRB
REF_STAT( 6,3) =  1.40_JPRB
REF_STAT( 7,3) =  1.40_JPRB
REF_STAT( 8,3) =  1.40_JPRB
REF_STAT( 9,3) =  1.40_JPRB
REF_STAT(10,3) =  1.50_JPRB
REF_STAT(11,3) =  1.60_JPRB
REF_STAT(12,3) =  1.70_JPRB
REF_STAT(13,3) =  1.80_JPRB
REF_STAT(14,3) =  1.90_JPRB
REF_STAT(15,3) =  2.00_JPRB
REF_STAT(16,3) =  2.10_JPRB
REF_STAT(17,3) =  2.20_JPRB
REF_STAT(18,3) =  2.30_JPRB
REF_STAT(19,3) =  2.40_JPRB

IF (NCONF /= 131) THEN
  REF_STAT( 1,4) =  2.50_JPRB
  REF_STAT( 2,4) =  2.50_JPRB
  REF_STAT( 3,4) =  2.50_JPRB
  REF_STAT( 4,4) =  2.60_JPRB
  REF_STAT( 5,4) =  2.70_JPRB
  REF_STAT( 6,4) =  2.80_JPRB
  REF_STAT( 7,4) =  3.20_JPRB
  REF_STAT( 8,4) =  3.50_JPRB
  REF_STAT( 9,4) =  3.90_JPRB
  REF_STAT(10,4) =  4.20_JPRB
  REF_STAT(11,4) =  4.40_JPRB
  REF_STAT(12,4) =  4.60_JPRB
  REF_STAT(13,4) =  4.60_JPRB
  REF_STAT(14,4) =  4.60_JPRB
  REF_STAT(15,4) =  4.60_JPRB
  REF_STAT(16,4) =  4.70_JPRB
  REF_STAT(17,4) =  5.00_JPRB
  REF_STAT(18,4) =  5.20_JPRB
  REF_STAT(19,4) =  5.40_JPRB
ELSE
  REF_STAT( 1,4) =  2.30_JPRB
  REF_STAT( 2,4) =  2.30_JPRB
  REF_STAT( 3,4) =  2.30_JPRB
  REF_STAT( 4,4) =  2.30_JPRB
  REF_STAT( 5,4) =  2.40_JPRB
  REF_STAT( 6,4) =  2.50_JPRB
  REF_STAT( 7,4) =  2.75_JPRB
  REF_STAT( 8,4) =  3.00_JPRB
  REF_STAT( 9,4) =  3.50_JPRB
  REF_STAT(10,4) =  3.70_JPRB
  REF_STAT(11,4) =  3.50_JPRB
  REF_STAT(12,4) =  3.50_JPRB
  REF_STAT(13,4) =  3.40_JPRB
  REF_STAT(14,4) =  3.30_JPRB
  REF_STAT(15,4) =  3.20_JPRB
  REF_STAT(16,4) =  3.70_JPRB
  REF_STAT(17,4) =  4.40_JPRB
  REF_STAT(18,4) =  4.90_JPRB
  REF_STAT(19,4) =  5.40_JPRB
ENDIF

REF_SST = 300000._JPRB

!**--------------------------------------------------------------------------
!**  - 2 - Normalisation de ces valeurs de reference.
!**        -----------------------------------------
!**

DO JI = 1 , JPNVS
  REF_STAT(JI,2) = RG * REF_STAT(JI,2)
  REF_STAT(JI,5) = _HALF_ * (RD*REF_STAT(JI,3)/REF_STAT(JI,2))**2
  REF_STAT(JI,5) = REAL(NINT( REF_STAT(JI,5) * 100._JPRB ),JPRB) * 0.01_JPRB
  REF_STAT(JI,6) = REF_STAT(JI,2) / (REF_STAT(JI,4) * ROMEGA)
  REF_STAT(JI,6) = REAL(NINT(REF_STAT(JI,6)*0.0001_JPRB),JPRB) * 10000._JPRB
ENDDO

!**--------------------------------------------------------------------------
!**  - 3 - Impressions.
!**        -----------
!**

WRITE(NULOUT,'('' CANAPE : definition du modele statistique '')')
WRITE(NULOUT,'(/,A62,/,(5F10.2),2X,F10.2)')&
&' pression   sigmaphi   sigmattt  sigmavuv    kp      portee  ',&
 &((REF_STAT(JJ,JI),JI=1,6),JJ=1,JPNVS)
WRITE(NULOUT,'(/)')

!**--------------------------------------------------------------------------
RETURN
END SUBROUTINE CANAPE
