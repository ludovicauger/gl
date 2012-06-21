SUBROUTINE CARACO
!--------------------------------------------------------------------
!   CARACO : mise a jour donnees sur observations
!   ------
!   auteur : Ph. Caille   04/90
!   modifs : Ph. Caille   05/93  passage du FOC au CMAFOC
!            Ph. Caille   03/96  passage du CMAFOC au CMAFOC
!            FT           07/98  reperage ancien/nouvel ordre
!            R. Ajjaji    06/98  changement de la dimension NMXWAG 
!            F. Taillefer 08/00  passage CMAFOC --> ODB
!--------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM    ,LRPLANE
USE YOMDIMO  , ONLY : NOBTOT
USE YOMOBA   , ONLY : MNBOTP
USE YOMDB    , ONLY : MOBHDR   ,ROBHDR   ,MDBLAT   ,MDBLON   ,MDBBOX   ,&
                     &MDBOTP   ,MDBTLA
USE YOMGEM   , ONLY : RSTRET   ,RC2P1    ,RC2M1
USE QALORI   , ONLY : QCAOBS   ,RCALPH


IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABOX, IOTP, JO

!     LOCAL REAL SCALARS
REAL_B :: ZGM, ZMUDEN, ZRMU, ZUS2C

!--------------------------------------------------------------------
!  - 1 -  Initialisations
!         ---------------

ZUS2C = _ZERO_
IF ( .NOT. LRPLANE ) ZUS2C = _ONE_ / (_TWO_*RSTRET)
IF ( LELAM ) ZGM = 3.5_JPRB

!--------------------------------------------------------------------
!  - 2 -  Boucle sur les observations
!         ---------------------------

DO JO = 1 , NOBTOT

!  - 2.1 -  calcul des numeros de boite pour chaque observation

  IABOX = 0
  CALL CABOTU (ROBHDR(JO,MDBLAT),ROBHDR(JO,MDBLON),IABOX)
  MOBHDR(JO,MDBBOX) = IABOX

!  - 2.2 -  alimentation tableau MNBOTP (nb obs par type - version locale)

  IOTP = MOBHDR(JO,MDBOTP)
  MNBOTP(IOTP) = MNBOTP(IOTP) + 1

!  - 2.3 -  remplissage QCAOBS

  IF ( .NOT. LELAM ) THEN
    ZRMU   = SIN(ROBHDR(JO,MDBTLA))
    ZMUDEN = RC2P1 + ZRMU * RC2M1
    ZGM    = ZMUDEN * ZUS2C
  ENDIF
  QCAOBS(2,JO) = EXP( RCALPH * (_ONE_/ZGM - ZGM) )
  QCAOBS(1,JO) = QCAOBS(2,JO)**2

ENDDO

!--------------------------------------------------------------------
RETURN
END SUBROUTINE CARACO
