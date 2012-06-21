SUBROUTINE RDBFLD(KPOS,KRDBMX,KFDPRE,KFDVAR)

!**** SUBROUTINE RDBFLD - GET THE (MAXIMUM) RDB-FLAG FOR DATUM

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        GET THE (MAXIMUM) RDB-FLAG FOR DATUM

!**   INTERFACE
!     ---------

!     ***CALL*RDBFLD(KPOS,KRDBMX,KFDPRE,KFDVAR)
!     WHERE KPOS   = POINTER TO THE DATUM IN CMA
!           KRDBMX = MAXIMUM RDB-FLAG FOR DATUM
!           KFDPRE = PRESSURE RDB-FLAG
!           KFDVAR = VARIABLE RDB-FLAG

!        RDBFLD IS CALLED BY SUBROUTINES FLGTST, VERCO

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMBDY , ONLY : NCMBPFBP ,NCMBVFBP ,NCMBFLBP ,NCMBFLOC
USE YOMDB    , ONLY : MOBODY   ,MDBRDFL


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDPRE
INTEGER_M :: KFDVAR
INTEGER_M :: KPOS
INTEGER_M :: KRDBMX



!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMRDFL


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

KRDBMX = 0
!*
!     ------------------------------------------------------------------

!        2.       GET THE (MAXIMUM) RDB-FLAG FOR DATUM
!                 ------------------------------------

!*          2.1   GET THE RDB-FLAG WORD

ICMRDFL = MOBODY(KPOS,MDBRDFL)

!*          2.2   PRESSURE RDB-FLAG

KFDPRE = IBITS(ICMRDFL,NCMBPFBP+NCMBFLBP,NCMBFLOC)
IF(KFDPRE > KRDBMX) KRDBMX = KFDPRE

!*          2.3   VARIABLE RDB-FLAG

KFDVAR = IBITS(ICMRDFL,NCMBVFBP+NCMBFLBP,NCMBFLOC)
IF(KFDVAR > KRDBMX) KRDBMX = KFDVAR
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
RETURN
END SUBROUTINE RDBFLD
