SUBROUTINE FPPS(KPROMA,KST,KND,KOPLEV,POROG,PGEOP,PT,PQ,PI,PL,PSP,PST,PSPPP)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMSTA   , ONLY : RDTDZ1
USE YOMCST   , ONLY : RG

#ifdef DOC

!**** *FPPS*  - FULL-POS pressure post-processing

!     PURPOSE.
!     --------
!        To compute the pressures of a set of surfaces, given their 
!        geopotentials

!**   INTERFACE.
!     ----------
!       *CALL* *FPPS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KPROMA  : horizontal dimension
!        KST     : start of work
!        KND     : depth of work
!        KOPLEV  : number of output surfaces
!        POROG   : input surface geopotential
!        PGEOP   : output geopotential
!        PT      : input temperature
!        PQ      : input specific moisture
!        PI      : input ice
!        PL      : input liquid water
!        PSP     : input surface pressure
!        PST     : input surface temperature
!        PSPPP   : output pressures

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 00-08-10 after VEINE
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KPROMA, KST, KND, KOPLEV

REAL_B, INTENT(IN) :: PT(KPROMA,NFLEVG), PQ(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PI(KPROMA,NFLEVG), PL(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PST(KPROMA), PSP(KPROMA)
REAL_B, INTENT(IN) :: POROG (KPROMA), PGEOP(KPROMA,KOPLEV)
REAL_B, INTENT(OUT) :: PSPPP(KPROMA,KOPLEV)


REAL_B :: ZPRESH(KPROMA,0:NFLEVG) ! Half levels input presures
REAL_B :: ZGEOPH(KPROMA,0:NFLEVG) ! Half levels input geopotentials
REAL_B :: ZR(KPROMA,NFLEVG)       ! Full levels R
REAL_B :: ZMDPHIS(KPROMA)         ! Difference (input PHIs - output PHI)
REAL_B :: ZPBLO(KPROMA)           ! output Ps for (output orog < input orog)
REAL_B :: ZPABV(KPROMA)           ! output Ps for (output orog > input orog)
REAL_B :: ZA(KPROMA)              ! =1 if (output orog < input orog) ; else =0
REAL_B :: ZTSC(KPROMA)            ! standart temperature for the output surface
REAL_B :: ZDTDPHI                 ! standart gradient dT/(g*dZ)

REAL_B :: ZDELP(KPROMA,NFLEVG), ZRDELP(KPROMA,NFLEVG), ZLNPR(KPROMA,NFLEVG)
REAL_B :: ZRTGR(KPROMA,NFLEVG), ZRPRE (KPROMA,NFLEVG), ZALPH(KPROMA,NFLEVG)
REAL_B :: ZRPP (KPROMA,NFLEVG), ZGEOPF(KPROMA,NFLEVG), ZKAP (KPROMA,NFLEVG)
REAL_B :: ZCP  (KPROMA,NFLEVG)

INTEGER_M :: IL(KPROMA) ! index of first input half level below output surface
INTEGER_M :: JLP, JLEV, JI

!---------------------------------------------------------------------------


!*       1.    COMPUTATION OF MODEL Cp, R AND R/Cp FROM Q
!              ------------------------------------------

CALL GPRCP(KPROMA,KST,KND,NFLEVG,PQ,PI,PL,ZCP,ZR,ZKAP)


!*       2.    COMPUTATION OF MODEL LEVELS PRESSURES & GEOPOTENTIALS
!              -----------------------------------------------------

ZPRESH(KST:KND,NFLEVG)=PSP(KST:KND)
CALL GPPREH(KPROMA,KST,KND,NFLEVG,VAH,VBH,ZPRESH)
CALL GPXYB(KPROMA,KST,KND,NFLEVG,VDELB,VC,ZPRESH,ZDELP,ZRDELP,ZLNPR,ZALPH,&
 &ZRTGR,ZRPRE,ZRPP)
ZGEOPH(KST:KND,NFLEVG)=POROG(KST:KND)
CALL GPGEO(KPROMA,KST,KND,NFLEVG,ZGEOPH,ZGEOPF,PT,ZR,ZLNPR,ZALPH)


!*       3.    COMPUTATION OF SURFACE PRESSURE
!              -------------------------------

ZDTDPHI=RDTDZ1/RG

DO JLP=1,KOPLEV

!*       3.1   Compare surfaces

  ZMDPHIS(KST:KND)=POROG(KST:KND)-PGEOP(KST:KND,JLP)
  ZA(KST:KND)=MAX(_ZERO_,SIGN(_ONE_,ZMDPHIS(KST:KND)))


!*       3.2   Case (output orog < input orog) : use msl pressure calculation

  IF (MAXVAL(ZA(KST:KND)) > _ZERO_) THEN

    ZTSC(KST:KND)=PST(KST:KND)-ZDTDPHI*ZMDPHIS(KST:KND)
    CALL PPPMER(KPROMA,KST,KND,PSP,ZMDPHIS,PST,ZTSC,ZPBLO)

  ELSE

    ZPBLO(KST:KND)=_ZERO_

  ENDIF


!*       3.3   Case (output orog > input orog) : P=Po.exp((Phi-Phio)/RT) 

  IF (MINVAL(ZA(KST:KND)) < _ONE_) THEN

!*       3.3.1  Find nearest model half level below output surface 

    IL(KST:KND)=NFLEVG
    DO JLEV = NFLEVG, 1, -1
      DO JI = KST,KND
        IL(JI) = IL(JI) + &
         &MAX(_ZERO_,SIGN(_ONE_,PGEOP(JI,JLP)-ZGEOPH(JI,JLEV)))*&
         &(JLEV-IL(JI))
      ENDDO
    ENDDO

!*       3.3.2 Compute pressure

    DO JI = KST,KND
      ZPABV(JI) = ZPRESH(JI,IL(JI))*&
       &EXP((ZGEOPH(JI,IL(JI))-PGEOP(JI,JLP))/(ZR(JI,IL(JI))*PT(JI,IL(JI))))
    ENDDO

  ELSE

    ZPABV(KST:KND)=_ZERO_

  ENDIF


!*       3.4   Combination 

  PSPPP(KST:KND,JLP)=ZA(KST:KND)*ZPBLO(KST:KND) &
   &+(_ONE_-ZA(KST:KND))*ZPABV(KST:KND)

ENDDO

!-------------------------------------------------------------------------

RETURN
END SUBROUTINE FPPS
