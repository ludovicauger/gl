      SUBROUTINE OULAN_TRAITEMENTS
!-----------------------------------------------------------------------
!  SP OULAN_TRAITEMENTS : creation d'un fichier BUFR pour les QUIKSCAT
!  --------------------   ou extractions successives, par types de messages
!  Auteur               : Ph. Caille
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"

!--------------------------------------------------------------------

      IF ( L_QUIKSCAT_BUFR ) THEN
        CALL OULAN_QUIKSCAT_BUFR(NBQUIKSCAT,ALANZA,ALASZA,ALOOZA,ALOEZA)
      ELSE
        CALL OULAN_EXTRACT
      ENDIF

!--------------------------------------------------------------------

      RETURN
      END
