SUBROUTINE COPPZ(KGL1,KGL2,KSTART,KPROF,PQT,PTT,PQOUT,PTOUT)
!****-------------------------------------------------------------------
!**** *COPPZ* - COPY FROM GRID-POINT TO GRID POINT ARRAY.
!****----------------------------------------------------
!**   Interface.
!     ----------
!        *CALL* *COPPZ(...)
!        Explicit arguments :
!        --------------------
!        KGL1,KGL2 : first and last latitude of computations
!        PQT       : first array to be transferred from
!        PTT       : second array to be transferred from
!        PQOUT     :first array to be transferred to
!        PTOUT     : second array to be transferred to
!        Implicit arguments :
!        --------------------
!     Method.
!     -------
!     Externals.
!     ----------
!     Reference.
!        J-N. Thepaut  *ECMWF*
!     Modifications.
!     --------------
!        Original   : 94-04-06
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LMESSP
USE YOMSC2   , ONLY : NCIST    ,NCIEND


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KPROF
INTEGER_M :: KSTART




!     ------------------------------------------------------------------
!     arrays.
!     -------
REAL_B :: PQT(NPROMA,NFLEVG), PTT(NPROMA,NFLEVG)
REAL_B :: PTOUT(NPROMA,NFLEVG), PQOUT(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDC, ISTC, JLEV, JROF

!     ------------------------------------------------------------------
!*       1.    Copy of  arrays/work files.
!              --------------------------------------
IF (LMESSP) THEN
  ISTC  = KSTART
  IENDC = KPROF
ELSE
  ISTC  = NCIST(KGL1)
  IENDC = NCIEND(KGL2)
ENDIF

DO JLEV = 1, NFLEVG
  DO JROF = ISTC,IENDC
    PTOUT(JROF,JLEV) = PTT(JROF,JLEV)
    PQOUT(JROF,JLEV) = PQT(JROF,JLEV)
  ENDDO
ENDDO
!-----------------------------------------------------------------------
RETURN
END SUBROUTINE COPPZ
