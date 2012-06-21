SUBROUTINE CPACTND0(KSTART,KPROF,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,&
                    &PUT9,PVT9,PTT9,PQT9,PLT9,PIT9,&
                    &PRES,PSDIVD,PSDIVA,&
                    &PTENDU,PTENDV,PTENDT,PTNDPS,LDTEND)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCST   , ONLY : RD
USE YOMDYN   , ONLY : NLOSP    ,TDT
USE YOMPHY   , ONLY : NDPSFI
USE YOMCT0   , ONLY : LSPRT

#ifdef DOC

!**** *CPACTND0*  - ACCUMULATION OF DIABATIC TENDENCIES - PART 0.

!     Purpose.
!     --------

!        Computation of diabatic tendencies :
!           - tendencies for U and V if LDZERO=.FALSE.
!           - tendency for T [or (RT)/Rd]
!           - delta-m terms for Ps

!**   Interface.
!     ----------
!        *CALL* *CPACTND0(..)

!        Explicit arguments :
!        --------------------
!      Input :
!        KSTART    : start adress in buffer
!        KPROF     : end adress in buffer
! appel par CPG
!        PUT1      : U at time t-dt after calls to physics
!        PVT1      : V at time t-dt after calls to physics
!        PTT1      : T at time t-dt after calls to physics
!        PQT1      : Q at time t-dt after calls to physics
!        PLT1      : L at time t-dt after calls to physics
!        PIT1      : I at time t-dt after calls to physics
!        PUT9      : U at time t-dt before calls to physics
!        PVT9      : V at time t-dt before calls to physics
!        PTT9      : T at time t-dt before calls to physics
!        PQT9      : Q at time t-dt before calls to physics
!        PLT9      : L at time t-dt before calls to physics
!        PIT9      : I at time t-dt before calls to physics
! appel par CPGLAG
!        PUT1      : U at time t+dt after calls to physics
!        PVT1      : V at time t+dt after calls to physics
!        PTT1      : T at time t+dt after calls to physics
!        PQT1      : Q at time t+dt after calls to physics
!        PLT1      : L at time t+dt after calls to physics
!        PIT1      : I at time t+dt after calls to physics
!        PUT9      : U at time t+dt before calls to physics
!        PVT9      : V at time t+dt before calls to physics
!        PTT9      : T at time t+dt before calls to physics
!        PQT9      : Q at time t+dt before calls to physics
!        PLT9      : L at time t+dt before calls to physics
!        PIT9      : I at time t+dt before calls to physics
! appel par CPG
!        PSDIVD    : sum of divergence + rain term
!        PSDIVA    : sum of divergence
! appel par CPGLAG (NDPSFI=0 in this case)
!        PSDIVD    : anything
!        PSDIVA    : anything
!        PRES      : half-level pressure
!      Input / Output :
!        PTENDU    : diabatic tendency for u
!        PTENDV    : diabatic tendency for v
!      Output :
!        PTENDT    : diabatic tendency for T [or (RT)/Rd]
!        PTNDPS    : diabatic tendency for ps
!      Input :
!        LDTEND    : if .TRUE., tendencies for U and V are taken from CPTEND,
!                               delta-m tendency for Ps can computed
!                    if .FALSE., tendencies for U and V have to be computed,
!                               no delta-m tendency for Ps
!                    corresponds to LEZERO (ECMWF physics)

!        Implicit arguments :
!        --------------------
!        NDPSFI in YOMPHY ( delta-m or not )

!     Method.
!     -------
!        see CPDYN

!     Modifications.
!     --------------
!        Original : 92-05-25  D. Giard
!        D. Giard : 92-11-26  adapted to ECMWF physics
!        D. Giard : 93-05-24  ACUMTND0 --> CPACTND0 to avoid confusion
!                             with french physics package
!        C. Temperton: 94-05-20  Spectral RT option
!        L. Isaksen: 96-02-20  NFLEV --> NFLEVG
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KSTART

!     DUMMY LOGICAL SCALARS
LOGICAL LDTEND




!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.

REAL_B :: PUT1(NPROMA,NFLEVG), PUT9(NPROMA,NFLEVG)
REAL_B :: PVT1(NPROMA,NFLEVG), PVT9(NPROMA,NFLEVG)
REAL_B :: PTT1(NPROMA,NFLEVG), PTT9(NPROMA,NFLEVG)
REAL_B :: PQT1(NPROMA,NFLEVG), PQT9(NPROMA,NFLEVG)
REAL_B :: PLT1(NPROMA,NFLEVG), PLT9(NPROMA,NFLEVG)
REAL_B :: PIT1(NPROMA,NFLEVG), PIT9(NPROMA,NFLEVG)
REAL_B :: PRES(NPROMA,0:NFLEVG)
REAL_B :: PSDIVA(NPROMA,0:NFLEVG), PSDIVD(NPROMA,0:NFLEVG)
REAL_B :: PTENDU(NPROMA,NFLEVG), PTENDV(NPROMA,NFLEVG)
REAL_B :: PTENDT(NPROMA,NFLEVG), PTNDPS(NPROMA)

REAL_B :: ZR9(NPROMA,NFLEVG), ZR1(NPROMA,NFLEVG)
REAL_B :: ZDUM1(NPROMA,NFLEVG), ZDUM2(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDT, ZFLAG


ZDT = _ONE_/TDT

!*       1.    COMPUTE TENDENCIES FOR T AND PS

IF (LSPRT) THEN
  CALL GPRCP(NPROMA,KSTART,KPROF,NFLEVG,PQT9,PIT9,PLT9,ZDUM1,ZR9,ZDUM2)
  CALL GPRCP(NPROMA,KSTART,KPROF,NFLEVG,PQT1,PIT1,PLT1,ZDUM1,ZR1,ZDUM2)
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTENDT(JROF,JLEV)=(ZR1(JROF,JLEV)*PTT1(JROF,JLEV)-&
       &ZR9(JROF,JLEV)*PTT9(JROF,JLEV))*ZDT/RD
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTENDT(JROF,JLEV)=(PTT1(JROF,JLEV)-PTT9(JROF,JLEV)) * ZDT
    ENDDO
  ENDDO
ENDIF

DO JROF=KSTART,KPROF
  PTNDPS(JROF)= _ZERO_
ENDDO

!*       2.    DELTA-M TERMS

IF (NDPSFI == 1.AND. LDTEND) THEN

  DO JROF=KSTART,KPROF
    ZFLAG= _ZERO_
    IF (NLOSP == 0) THEN
      ZFLAG= _ONE_/PRES(JROF,NFLEVG)
    ELSEIF (NLOSP == 1) THEN
      ZFLAG= _ONE_
    ENDIF
    PTNDPS(JROF)=(PSDIVA(JROF,NFLEVG)-PSDIVD(JROF,NFLEVG)) * ZFLAG
  ENDDO

ENDIF

!*       3.    COMPUTE TENDENCIES FOR U AND V IF NEEDED

IF (.NOT.LDTEND) THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTENDU(JROF,JLEV)=(PUT1(JROF,JLEV)-PUT9(JROF,JLEV)) * ZDT
      PTENDV(JROF,JLEV)=(PVT1(JROF,JLEV)-PVT9(JROF,JLEV)) * ZDT
    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE CPACTND0
