SUBROUTINE SUSCM(KULOUT)

#ifdef DOC

!**** *SUSCM*   - Initialize MODULE YOMSCM controlling extraction of Single-Column profiles.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUSCM(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        MODULE YOMSCM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        J.M. Piriou.

!     Modifications.
!     --------------
!        Original : 2002-03-17
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YOMSCM  , ONLY : &
& LGSCM, NFRSCM, NSCMTS, NSCM_SPACE_S &
& , GSCM_LON1, GSCM_LON2, GSCM_LAT1, GSCM_LAT2 &
& , GSCM_RADIUS, NSCM_ADD_SAMPL
!
IMPLICIT NONE
!
!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT,J
!
#include "namscm.h"
!
!
!-------------------------------------------------
! 1. Default values.
!-------------------------------------------------
!
LGSCM=.FALSE.
NFRSCM=1
NSCMTS=0
NSCM_SPACE_S=0
NSCM_ADD_SAMPL=1
GSCM_LON1=_ZERO_
GSCM_LON2=_ZERO_
GSCM_LAT1=_ZERO_
GSCM_LAT2=_ZERO_
GSCM_RADIUS=2.E-04_JPRB
!     ------------------------------------------------------------------
!
!*       2.    Modify default values.
!              ----------------------
!
CALL POSNAM(NULNAM,'NAMSCM')
READ(NULNAM,NAMSCM)
!     ------------------------------------------------------------------
!
!*       3.    Print final values.
!              -------------------
!
WRITE(UNIT=KULOUT,FMT='(A)') ' MODULE YOMSCM'
WRITE(UNIT=KULOUT,FMT='(A,L5)') '   LGSCM = ',LGSCM
IF(LGSCM) THEN
   WRITE(UNIT=KULOUT,FMT='(3(A,I5),5(A,G12.6))') &
   & '   NFRSCM = ',NFRSCM &
   & ,'NSCM_SPACE_S = ',NSCM_SPACE_S &
   & ,'NSCM_ADD_SAMPL = ',NSCM_ADD_SAMPL &
   & ,'GSCM_LON1 = ',GSCM_LON1 &
   & ,'GSCM_LON2 = ',GSCM_LON2 &
   & ,'GSCM_LAT1 = ',GSCM_LAT1 &
   & ,'GSCM_LAT2 = ',GSCM_LAT2 &
   & ,'GSCM_RADIUS = ',GSCM_RADIUS
   WRITE(KULOUT,*) '   NSCMTS =  ',NSCMTS(0),(NSCMTS(J),J=1,ABS(NSCMTS(0)))
ENDIF
END
