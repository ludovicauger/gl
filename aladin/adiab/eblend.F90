SUBROUTINE EBLEND(KLEVSUR,KLEV,PSP,PSPBL)

!**** *EBLEND*  - Routine to couple in spectral space

!     Purpose.
!     --------
!           Spectral blending
!**   Interface.
!     ----------
!        *CALL* *EBLEND(.....)*

!        Explicit arguments :
!       KLEVSUR: first dimension of arrays
!          KLEV: effective value of first dimension
!           PSP: input arpege field (from e927), output blended field
!         PSPBL: input aladin forecast spectral field ("guess")


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation


!     Author.
!     -------
!        G. Radnoti LACE
!     Modifications.
!     --------------
!        Original : 15/11/1996
!        Modified 97-04-25 VALPARAISO group : adaptation for distributed
!                                             memory
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM as global adresses


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM
USE YOMCT0   , ONLY : NI0      ,NI1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KLEVSUR


!     DUMMY REAL ARRAYS
REAL_B,INTENT(INOUT) :: PSP(KLEVSUR,NSPEC2),PSPBL(KLEVSUR,NSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFRE, IM, JLEV, JMLOC, JN

!     LOCAL REAL SCALARS
REAL_B :: Z1, ZALP, ZMAX, ZTWN


DO JLEV=1,KLEV
  IFRE=1
  DO JMLOC=1, NUMP
    IM=MYMS(JMLOC)
    DO  JN=0,NCPLM(IM)-1
      ZTWN=REAL(NMSMAX,JPRB)*SQRT(REAL(IM*IM,JPRB)/REAL(NMSMAX*NMSMAX,JPRB) +&
       &REAL(JN*JN,JPRB)/REAL(NSMAX*NSMAX,JPRB))
      IF (ZTWN < REAL(NI0,JPRB)) THEN
        ZALP=_ZERO_
      ELSEIF (ZTWN > REAL(NI1,JPRB)) THEN
        ZALP=_ONE_
      ELSE
        Z1=ZTWN-REAL(NI0,JPRB)+1
        ZMAX=REAL(NI1-NI0+2,JPRB)
        ZALP=3._JPRB*Z1*Z1/(ZMAX*ZMAX) - _TWO_*Z1*Z1/(ZMAX*ZMAX)
      ENDIF
      PSP(JLEV,IFRE)=(_ONE_-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,IFRE)
      IFRE=IFRE+1
      PSP(JLEV,IFRE)=(_ONE_-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,IFRE)
      IFRE=IFRE+1
      PSP(JLEV,IFRE)=(_ONE_-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,IFRE)
      IFRE=IFRE+1
      PSP(JLEV,IFRE)=(_ONE_-ZALP)*PSP(JLEV,IFRE)+ZALP*PSPBL(JLEV,IFRE)
      IFRE=IFRE+1
    ENDDO  !JN
  ENDDO  !JMLOC
ENDDO  !JLEV

RETURN
END SUBROUTINE EBLEND
