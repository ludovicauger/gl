SUBROUTINE EXPBESUA(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,&
                    &PZO,LDBELS,LDBLES,POROG,&
                    &PRESH,PT,&
                    &PPPP,&
                    &PRESH5,PT5)

!**** *EXPBESUA* - EXTRAPOLATE P BELOW SURFACE  (ADJOINT)

!     PURPOSE.
!     --------

!        COMPUTES SURFACE PRESSURE BELOW MODEL'S SURFACE (ADJOINT)

!**   INTERFACE.
!     ----------

!        *CALL* *EXPBESUA(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
!                         PZO,LDBELS,LDBLES,POROG,
!                         PRESH,PT,
!                         PPPP,
!                         PRESH5,PT5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.
!        KSTART                    - START OF WORK.
!        KPROF                     - DEPTH OF WORK.
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION
!        PZO                       - POST-PROCESSING LEVEL HEIGHTS
!        LDBELS                    - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.
!        POROG                     - MODEL OROGRAPHY.
!        PRESH                     - HALF LEVEL PRESSURE
!        PT                        - TEMPERATURE
!        PPPP                      - POST-PROCESSED PRESSURE
!        PRESH5                    - HALF LEVEL PRESSURE
!        PT5                       - TEMPERATURE

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,YOMGEM,YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS
!     ---------

!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC     *ECMWF*

!     MODIFICATIONS.
!     --------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RG       ,R        ,RD
USE YOMSTA   , ONLY : RDTDZ1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KLEVP
INTEGER_M :: KLOLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B ::&
 &PZO    (KPROMA,  KLEVP     )&
 &,PRESH5 (KPROMA,0:NFLEVG    ),PRESH  (KPROMA,0:NFLEVG    )&
 &,PT5    (KPROMA             ),PT     (KPROMA             )&
 &,ZT5    (KPROMA             ),ZT     (KPROMA             )&
 &,ZALPHA5(KPROMA             ),ZALPHA (KPROMA             )&
 &,POROG  (KPROMA             )&
 &,PPPP   (KPROMA,  KLEVP     )
LOGICAL LDBELS (KPROMA,  KLEVP     ),LDBLES (         KLEVP     )

!     LOCAL INTEGER SCALARS
INTEGER_M :: J0, JL, JLEVP

!     LOCAL REAL SCALARS
REAL_B :: Z1, Z15, Z2, Z25, Z3, Z35, Z4, Z45, ZDTDZSG,&
          &ZOROG, ZT0, ZT05, ZTX, ZTY

!     ------------------------------------------------------------------

!*       1.    EXTRAPOLATE PRESSURE BELOW MODEL'S SURFACE
!              ------------------------------------------


!*       1.0   PRE-SET

DO J0=KSTART,KPROF
  ZALPHA(J0)     =_ZERO_
  ZT    (J0)     =_ZERO_
ENDDO

!*       1.1   PRE-CALCULATION

ZTX=290.5_JPRB
ZTY=255.0_JPRB
ZDTDZSG=-RDTDZ1/RG
DO JL=KSTART,KPROF
  IF(PT5   (JL) < ZTY) THEN
    ZT5   (JL)=_HALF_*(ZTY+PT5   (JL))
  ELSEIF(PT5   (JL) < ZTX) THEN
    ZT5   (JL)=PT5   (JL)
  ELSE
    ZT5   (JL)=_HALF_*(ZTX+PT5   (JL))
  ENDIF

  ZT05=ZT5   (JL)+ZDTDZSG*POROG(JL)
  IF(ZTX > ZT5   (JL) .AND. ZT05 > ZTX) THEN
    ZT05=ZTX
  ELSEIF(ZTX <= ZT5   (JL) .AND. ZT05 > ZT5   (JL)) THEN
    ZT05=ZT5   (JL)+0.0001_JPRB
  ENDIF

  ZOROG=SIGN(MAX(_ONE_,ABS(POROG(JL))),POROG(JL))
  ZALPHA5(JL)=RD*(ZT05-ZT5   (JL))/ZOROG
ENDDO

!*       1.2   EXTRAPOLATION

DO JLEVP=KLOLEV,KLEVP
  IF(LDBLES(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IF(LDBELS(JL,JLEVP)) THEN
        Z15            = (POROG(JL)-PZO(JL,JLEVP))*ZALPHA5(JL)
        Z25            = Z15/(RD*ZT5   (JL))
        Z35            = Z25 + _ONE_
        Z45            = LOG(Z35)/ZALPHA5(JL) +LOG(PRESH5(JL,NFLEVG))

        Z4             =_ZERO_
        Z3             =_ZERO_
        Z2             =_ZERO_
        Z1             =_ZERO_


        Z4             =Z4 +PPPP(JL,JLEVP)*EXP(Z45)

        Z3             =Z3 +Z4*(_ONE_/(ZALPHA5(JL)*Z35))

        ZALPHA(JL)     =ZALPHA(JL) +Z4*(-LOG(Z35)/ZALPHA5(JL)**2)

        PRESH(JL,NFLEVG)=PRESH(JL,NFLEVG) +Z4*(_ONE_/PRESH5(JL,NFLEVG))

        Z2             =Z2 +Z3

        Z1             =Z1 +Z2*(_ONE_/(RD*ZT5   (JL)))

        ZT(JL)         =ZT(JL) +Z2*(-Z15/(RD*ZT5   (JL)**2))

        ZALPHA(JL)     =ZALPHA(JL) +Z1*(POROG(JL)-PZO(JL,JLEVP))
      ENDIF
    ENDDO
  ENDIF
ENDDO

DO JL=KSTART,KPROF
  ZT0=_ZERO_

  ZOROG=SIGN(MAX(_ONE_,ABS(POROG(JL))),POROG(JL))
  ZT0=ZT0+(RD/ZOROG)*ZALPHA(JL)
  ZT(JL)=ZT(JL)-(RD/ZOROG)*ZALPHA(JL)

  ZT05=ZT5(JL)+ZDTDZSG*POROG(JL)
  IF(ZTX > ZT5(JL) .AND. ZT05 > ZTX) THEN
    ZT0=_ZERO_
  ELSEIF(ZTX <= ZT5(JL) .AND. ZT05 > ZT5(JL)) THEN
    ZT(JL)=ZT(JL)+ZT0
  ELSE
    ZT(JL)=ZT(JL)+ZT0
  ENDIF

  IF(PT5(JL) < ZTY)          THEN
    PT(JL)=PT(JL)+_HALF_*ZT(JL)
  ELSEIF(PT5(JL) < ZTX)       THEN
    PT(JL)=PT(JL)+ZT(JL)
  ELSE
    PT(JL)=PT(JL)+_HALF_*ZT(JL)
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EXPBESUA


