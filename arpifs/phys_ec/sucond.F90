!OPTIONS XOPT(HSFUN)
SUBROUTINE SUCOND ( KULOUT , KLEV , PETA )

!**** *SUCOND* - INITIALIZE COMMON YOECND CONTROLLING LARGE-SCALE COND.

!     PURPOSE.
!     --------
!           INITIALIZE YOECND, THE COMMON THAT CONTROLS THE
!           LARGE-SCALE CONDENSATION ROUTINE OF THE MODEL.

!**   INTERFACE.
!     ----------
!        CALL *SUCOND* FROM *SUPHEC*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECND

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG
USE YOEPHY   , ONLY : LEEVAP
USE YOECND   , ONLY : CEVAPCU  ,REPFLM   ,REPFLS   ,REPQMI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KULOUT



!      ----------------------------------------------------------------

!*       0.    ARRAY DIMENSIONS
!              ----------------

REAL_B :: PETA(KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK


!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


DO JK=1,KLEV
  IF(LEEVAP) THEN
    CEVAPCU(JK)=1.93E-6_JPRB*261._JPRB*SQRT(1.E3_JPRB/(38.3_JPRB*0.293_JPRB)&
     &*SQRT(PETA(JK))) * _HALF_/RG
  ELSE
    CEVAPCU(JK)=_ZERO_
  ENDIF
ENDDO

REPFLM=1.E-24_JPRB
REPFLS=SQRT(REPFLM)

REPQMI=1.E-12_JPRB

!     -----------------------------------------------------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOECND '')')

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE SUCOND
