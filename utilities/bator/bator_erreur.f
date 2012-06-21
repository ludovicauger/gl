      SUBROUTINE BATOR_ERREUR( CPLANTE )
C-----------------------------------------------------------------------
C  SP BATOR_ERREUR : fin d'execution sur erreur
C  ---------------   
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
#include "bator_yomcsts.h"
C-----------------------------------------------------------------------
      CHARACTER   CPLANTE*15
C
      WRITE (NULOUT,101) CPLANTE
 101  FORMAT(//,' Fin d''execution sur erreur dans le sous-programme ',
     S       A15,//)
C
C-----------------------------------------------------------------------
C
      STOP 1
      END
