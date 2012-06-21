SUBROUTINE GENADA(PREPORT,KRLN,KNADA)

!**** SUBROUTINE GENADA - GET NUMBER OF ACTIVE DATA IN THE REPORT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET NUMBER OF ACTIVE DATA IN THE REPORT

!**   INTERFACE
!     ---------

!     ***CALL GENADA(PREPORT,KRLN,KNADA)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KNADA   = NUMBER OF ACTIVE DATA IN THE REPORT

!        GENADA IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER THE REPORT AND COLLECT THE NUMBER OF ACTIVE DATA

!*    EXTERNALS
!     ---------

!        GEDSTA   - GET DATUM STATUS

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : Renew the subroutine call
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMHDR , ONLY : NCMNLV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNADA
INTEGER_M :: KRLN




REAL_B :: PREPORT(KRLN)
INTEGER_M :: IDSTA(4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INLV, INUMB, JNLV


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
KNADA = 0
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE REPORT, DATUM BY DATUM
!                 ------------------------------------

INLV = INTREA(PREPORT(NCMNLV))
DO JNLV = 1, INLV
!*
!           2.1   GET DATUM STATUS

  CALL GEDSTA(PREPORT,KRLN,JNLV,INUMB,IDSTA)
!*
!           2.2   CHECK WHETHER THE REPORT STATUS IS PAS/REJ/BLA

  IF((IDSTA(2) == 1.OR. IDSTA(3) == 1.OR. IDSTA(4) == 1) .AND.&
   &(IDSTA(1) /= 1)) CYCLE
!*
!           2.3   INCREASE THE NUMBER OF ACTIVE DATA

  KNADA = KNADA + 1
!*
!           2.4   CLOSE THE LOOP OVER THE REPORT

ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
RETURN
END SUBROUTINE GENADA


