SUBROUTINE CHREVE(PREPORT,KRLN,KEVENT)

!**** SUBROUTINE CHREVE - CHANGE (ADD) REPORT EVENT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        CHANGE REPORT EVENT

!**   INTERFACE
!     ---------

!     ***CALL CHREVE(PREPORT,KRLN,KEVENT)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KEVENT = NUMBER OF REPORT EVENT TO BE ADDED

!        CHREVE IS CALLED BY SUBROUTINES PRECH, SELEC, ...

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMHDR , ONLY : NCMREV1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEVENT
INTEGER_M :: KRLN



#include "fcobs.h"

REAL_B :: PREPORT(KRLN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMREV1

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
!*
!     ------------------------------------------------------------------

!        2.       CHANGE REPORT EVENT
!                 -------------------

ICMREV1 = INTREA(PREPORT(NCMREV1))
INVAL   = 1
ICMREV1 = INSERT(ICMREV1, INVAL, KEVENT-1)
PREPORT(NCMREV1) = REAINT(ICMREV1)
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
RETURN
END SUBROUTINE CHREVE


