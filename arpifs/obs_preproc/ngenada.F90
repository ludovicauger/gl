SUBROUTINE NGENADA(KCURPO,KNADA)

!**** SUBROUTINE GENADA - GET NUMBER OF ACTIVE DATA IN THE REPORT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET NUMBER OF ACTIVE DATA IN THE REPORT

!**   INTERFACE
!     ---------

!     ***CALL NGENADA(KCURPO,KNADA)
!     WHERE KCURPO  = CURRENT REP POINTER
!           KNADA   = NUMBER OF ACTIVE DATA IN THE REPORT

!        NGENADA IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER THE REPORT AND COLLECT THE NUMBER OF ACTIVE DATA

!*    EXTERNALS
!     ---------

!        NGEDSTA  - GET DATUM STATUS

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : Renew the subroutine call
!     ------------------------------------------------------------------


#include "tsmbkind.h"


USE YOMDB    , ONLY : MLNKH2B, MOBODY, MDBDSTA

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNADA
INTEGER_M :: KCURPO




INTEGER_M :: IDSTA(4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INUMB, JNLV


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

DO JNLV = MLNKH2B(KCURPO),MLNKH2B(KCURPO+1)-1
!*
!           2.1   GET DATUM STATUS

  CALL NGEDSTA(MOBODY(JNLV,MDBDSTA),INUMB,IDSTA)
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
END SUBROUTINE NGENADA
