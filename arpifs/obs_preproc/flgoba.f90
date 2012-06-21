      SUBROUTINE FLGOBA(KWAG,LDOK)

!**** SUBROUTINE FLGOBA - DELETE BAD WAGONS OF OBA

!        P. MOLL    CNRM/GMAP    18/04/1994

!**   PURPOSE
!     -------

!        DELETE BAD WAGONS CHECKED BY PREVIOUS OI ANALYSIS

!**   INTERFACE
!     ---------

!        CALL FLGOBA(KCURPO,KWAG,LDOK)
!           KWAG  = ADDRESS OF THE WAGON

!        FLGOBA IS CALLED BY SUBROUTINE CLNOBA

!**   METHOD
!     ------


!**   MODIFICATIONS
!     -------------
!        HEIKKI JARVINEN 95-09-20 : NEW CMA- FILE FORMAT
!        Philippe CAILLE 28 aout 1996 : NEW CMA- FILE FORMAT

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMBDY , ONLY : NCMFLG

      IMPLICIT LOGICAL(L)


#include "fcobs.h"
#include "qabitu.h"

!-----------------------------------------------------------------------

      LDOK   = .TRUE.
      IFLG   = INTREA(ROBSAR(KWAG+NCMFLG))
      ICQFCO = KBITLU(IFLG,1,1)
      IF ( ICQFCO.NE.1 ) LDOK=.FALSE.

!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE FLGOBA

