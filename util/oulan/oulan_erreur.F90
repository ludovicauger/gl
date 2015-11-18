      SUBROUTINE OULAN_ERREUR( CPLANTE )
!-----------------------------------------------------------------------
!  SP OULAN_ERREUR : fin d'execution sur erreur
!  ---------------
!  Auteur        : Ph. Caille                                   11/94
!  Modifications :
!-----------------------------------------------------------------------

#include "oulan_yomcsts.h"

!-----------------------------------------------------------------------
      CHARACTER   CPLANTE*15
!
      WRITE (NULOUT,101) CPLANTE
 101  FORMAT(//,' Fin d''execution sur erreur dans le sous-programme ', &
     &       A15,//)
!
!-----------------------------------------------------------------------
!
      STOP 1
      END
