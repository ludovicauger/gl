FUNCTION FTIDEME(KHMO,KVMO,KVMOD)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NXMAX
USE YOMLUN   , ONLY : NULOUT
USE YOMNMIB  , ONLY : FREQ2

#ifdef DOC

! Facteur corrigeant la tendance (diabatique) a la derniere iteration
! d'INMN pour les ondes de maree dans le schema d'EMERAUDE
! Correction to be applied to diabatic tendencies at the last iteration
! of NNMI for tidal waves with the EMERAUDE diabatic scheme

! KHMO : mode horizontal (6*NXPEC)                     (horizontal mode)
! KVMO : mode vertical (KVMOD)                         (vertical mode)
! ZFREQP : frequence propre du mode (FREQ2)            (eigenfrequency)
! ZFREQD : frequence de forcage, diurne ou semi-diurne (tidal frequency)
!  ( a -2*OMEGA pres)                                  (both reduced)

#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KHMO
INTEGER_M :: KVMO
INTEGER_M :: KVMOD



REAL_B :: FTIDEME

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZB, ZFR, ZFREQD, ZFREQP


IF ((KVMO > KVMOD).OR.(KHMO <= 6*(NXMAX+1)).OR.(KHMO > 18*NXMAX)) THEN
  WRITE (NULOUT,999)
  999 FORMAT(' VERIFIER LA DEFINITION DES ONDES DE MAREE')
  FTIDEME= _ONE_
  RETURN
ENDIF

ZFREQP= FREQ2(KHMO,KVMO)
IF (KHMO <= 6*(2*NXMAX+1)) THEN
  ZFREQD= -_HALF_
ELSE
  ZFREQD= -_ONE_
ENDIF

ZA= .2_JPRB
ZB= SQRT(MAX(_ZERO_,_ONE_-((ZFREQP/ZFREQD-_ONE_)/ZA)**2))
ZFR= (ZFREQD-ZB*ZFREQP)/(_ONE_-ZB)

FTIDEME= ZFREQP/(ZFREQP-ZFR)
RETURN
END FUNCTION FTIDEME
