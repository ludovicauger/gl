SUBROUTINE SUOVLP ( KLEV )
  
!***** *SUOVLP*   -INITIALIZE PROFILE OF ALPHA1

!**   INTERFACE.
!     ----------
!        CALL *SUOVLP* FROM *SUECRAD*
!              ------        -------
!
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 01-02-16
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOERAD   , ONLY : RAOVLP, RBOVLP
USE YOEOVLP  , ONLY : RA1OVLP
USE YOMSTA   , ONLY : STZ

IMPLICIT NONE

!     ------------------------------------------------------------------

!     DUMMY PARAMETERS

INTEGER_M :: KLEV

!     LOCAL INTEGER PARAMETERS

INTEGER_M :: JK

DO JK=1,KLEV
  RA1OVLP(JK)=RAOVLP*STZ(JK)+RBOVLP
END DO  

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUOVLP
