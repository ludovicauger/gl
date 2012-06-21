      SUBROUTINE CHRSTA(PREPORT,KRLN,CDRSTA)

!**** SUBROUTINE CHRSTA - CHANGE REPORT STATUS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        CHANGE REPORT STATUS TO ACTIVE/PASSIVE/REJECTED/BLACKLISTED

!**   INTERFACE
!     ---------

!     ***CALL CHRSTA(PREPORT,KRLN,CDRSTA)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           CDRSTA  = NEW REPORT STATUS

!        CHRSTA IS CALLED BY VARIOUS SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMRST   ,NCMRACBP ,NCMRPABP ,NCMRREBP ,
     &            NCMRBLBP
      USE YOMLUN   , ONLY : NULERR

      IMPLICIT LOGICAL(L)


      REAL PREPORT(KRLN)
      CHARACTER*8 CDRSTA

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

      ICMRST = INTREA(PREPORT(NCMRST))
      INVAL = 1
!*
!     ------------------------------------------------------------------

!        2.       CHANGE REPORT STATUS
!                 --------------------

!           2.1   ACTIVE

      IF(CDRSTA.EQ.'  ACTIVE') THEN
        ICMRST = INSERT(ICMRST, INVAL, NCMRACBP)

!           2.2   PASSIVE

      ELSEIF(CDRSTA.EQ.' PASSIVE') THEN
        ICMRST = INSERT(ICMRST, INVAL, NCMRPABP)

!           2.3   REJECT

      ELSEIF(CDRSTA.EQ.'  REJECT') THEN
        ICMRST = INSERT(ICMRST, INVAL, NCMRREBP)

!           2.4   BLACKLISTED

      ELSEIF(CDRSTA.EQ.'BLACKLST') THEN
        ICMRST = INSERT(ICMRST, INVAL, NCMRBLBP)

!           2.5   SOMETHING ELSE ?

      ELSE
        WRITE(NULERR,'('' *** UNKNOWN KEYWORD : '',A)') CDRSTA
        WRITE(NULERR,'(''     - TRY "  ACTIVE" '')')
        WRITE(NULERR,'(''           " PASSIVE" '')')
        WRITE(NULERR,'(''           "  REJECT" '')')
        WRITE(NULERR,'(''           "BLACKLST" '')')
        CALL ABOR1(' CHRSTA:UNKNOWN KEYWORD ')
      ENDIF

!           2.6   UPDATE STATUS WORD

      PREPORT(NCMRST)= REAINT(ICMRST)
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE CHRSTA
