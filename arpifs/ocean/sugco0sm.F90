SUBROUTINE SUGCO0SM

!**** *SUGCO0SM * - ROUTINE TO RESET TO 0 THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        RESET YOMGCO ARRAY TO 0

!**   INTERFACE.
!     ----------
!        *CALL* *SUGCO0SM*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGCO

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        C. DREVETON D'APRES SUGFU0 (25.05.92)
!        Modified 94-07-08 by M. Deque (additional diagnostics for sea-ice)
!        Modified 95-04-20 by M. Deque (additional diagnostics)
!        Modified 96-09-18 by P. Marquet : Unsigned modifs (15R2) of G.
!                                Mosdzynski : (JLON,JGL) -> (JL) loops
!        Modified 97-03-20 by M. Deque (fix of the above modifs)

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGENL
USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,&
            &FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,&
            &FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,&
            &TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL
USE YOMDPHY  , ONLY : NTSSG
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
USE YOMMP    , ONLY : MYSETB   ,NONL     ,NPTRFLOFF


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IBEG, IEND, IGL1, IGL2, J, JGL, JL

!      ----------------------------------------------------------------

!*       1.    SET YOMGCO TO 0.
!              ---------------

IF( LMESSP )THEN
  IGL1=1
  IGL2=NDGENL
ELSE
  IGL1=NDGSA
  IGL2=NDGEN
ENDIF

DO J=1,NTSSG+1
  DO JGL=IGL1,IGL2
    IF( NSTAGP(JGL) == 0 ) GOTO 1001
    IF( LMESSP )THEN
      IBEG=NSTAGP(JGL)
      IEND=NSTAGP(JGL)+NONL(NPTRFLOFF+JGL,MYSETB)-1
    ELSE
      IBEG=NSTAGP(JGL)+1
      IEND=NSTAGP(JGL)+NLOEN(JGL)
    ENDIF
    DO JL=IBEG,IEND
      FCHAS(JL,J)=_ZERO_
      FRSOS(JL,J)=_ZERO_
      FHUMS(JL,J)=_ZERO_
      FCHLL(JL,J)=_ZERO_
      FCHLN(JL,J)=_ZERO_
      FCHSS(JL,J)=_ZERO_
    ENDDO
    1001 CONTINUE
  ENDDO
ENDDO

DO JGL=IGL1,IGL2
  IF( NSTAGP(JGL) == 0 ) GOTO 2001
  IF( LMESSP )THEN
    IBEG=NSTAGP(JGL)
    IEND=NSTAGP(JGL)+NONL(NPTRFLOFF+JGL,MYSETB)-1
  ELSE
    IBEG=NSTAGP(JGL)+1
    IEND=NSTAGP(JGL)+NLOEN(JGL)
  ENDIF
  DO JL=IBEG,IEND
    STRSU(JL)=_ZERO_
    STRSV(JL)=_ZERO_
    RUIST(JL)=_ZERO_
    FHUML(JL)=_ZERO_
    FHUMN(JL)=_ZERO_
    FRLDS(JL)=_ZERO_
    QWPRO(JL)=_ZERO_
    TMAX2(JL)=-1000._JPRB
    TMIN2(JL)=1000._JPRB
    HSNOW(JL)=_ZERO_
    TSUR2(JL)=_ZERO_
    TSTS (JL)=_ZERO_
    TSFL (JL)=_ZERO_
  ENDDO
  2001 CONTINUE
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGCO0SM
