FUNCTION CAQUAD (PLA1,PLO1,PLA2,PLO2)
!****--------------------------------------------------------------------
!****  *CAQUAD* : Determination du quadrant
!****   ------
!****   Auteur :     FT  06/95
!****--------------------------------------------------------------------
!**
!**   Cette fonction existait auparavant dans le comdeck QADITS.
!**   Mais elle utilisait la fonction cray CVMGP, qui n'est pas un
!**   standard en fortran 90. Il a donc fallu la modifier.
!**
!**----------------------------------------------------------------------
!    DETERMINATION DE QUADRANT
!    =========================                        ^    .P2
!                                                     !   .
!    LE NUMERO DE QUADRANT NE DEPEND           2      !  .   1
!    QUE DU SIGNE DE SIN(BETA1) ET                    ! .
!    DE COS(BETA1) DEFINIS DANS QADITS.  ------------ P1------------> Est
!    DE CE FAIT ON UTILISE LES FONCTIONS              !
!    DONNANT LE NUMERATEUR SEUL POUR           3      !      4
!    CES CALCULS.                                     !

!****--------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RA


IMPLICIT NONE
REAL_B :: CAQUAD
REAL_B :: PLA1, PLO1, PLA2, PLO2

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFTQA1, IFTQA2


#include "qadits.h"

IF (CASI1N(PLA1,PLA2,COS(PLO2-PLO1)) >= _ZERO_) THEN
  IFTQA1=1
  IFTQA2=2
ELSE
  IFTQA1=4
  IFTQA2=3
ENDIF
IF (CACON (PLA2,SIN(PLO2-PLO1)) >= _ZERO_) THEN
  CAQUAD=IFTQA1
ELSE
  CAQUAD=IFTQA2
ENDIF

RETURN
END FUNCTION CAQUAD
