SUBROUTINE CAIFC1
!--------------------------------------------------------------------
!  DK CAIFC1 : Initialisation de NCMIFC1(1) a partir de NCMOMF
!  ---------   
!  auteur        : Ph. Caille  12/96
!  modifications : 
!--------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,NCMNLV
USE YOMCMBDY , ONLY : NCMOMF   ,NCMIFC1

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADO, IADW, ICMBFL, ICMBLN, ICMBRIL, ICMHLN, INLV, JO, JW


#ifdef DOC

!  Sequence d'appel     : CALL CAIFC1
!  ----------------
!  Arguments d'entree   : tout est dans les COMMON
!  ------------------
!  Arguments de sortie  : tout est dans les COMMON
!  -------------------
!  Sous-programme amont : CANARI
!  --------------------
!--------------------------------------------------------------------
#endif

#include "fcobs.h"

!--------------------------------------------------------------------

DO JO=1,NOBTOT
  IADO    = MOBPNT(JO)
  ICMHLN  = INTREA(ROBSAR(IADO+NCMHLN))
  ICMBLN  = INTREA(ROBSAR(IADO+NCMBLN))
  ICMBFL  = INTREA(ROBSAR(IADO+NCMBFL))
  ICMBRIL = INTREA(ROBSAR(IADO+NCMBRIL))
  INLV    = INTREA(ROBSAR(IADO+NCMNLV))

  DO JW=1,INLV
    IADW = IADO + ICMHLN + (JW-1)*ICMBLN
    ROBSAR(IADW+ICMBFL+ICMBRIL+NCMIFC1(1)) = ROBSAR(IADW+NCMOMF)
  ENDDO

ENDDO

!--------------------------------------------------------------------

RETURN
END SUBROUTINE CAIFC1
