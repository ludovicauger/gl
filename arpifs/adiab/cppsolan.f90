SUBROUTINE CPPSOLAN(KST,KEND,PGEMU,PGELAM,PMU0)

!**** *CPPSOLAN* - Computation of mean solar angle

!     Purpose. Computation of mean solar angle for obtaining 
!     -------- the radiation coeeficients for simpl.rad.scheme

!**   Interface.
!     ----------
!       *CALL* *CPPSOLAN(...)*

!     Explicit arguments: KST  - start address   (input)
!     ------------------- KEND - end address     (input)

!     Implicit arguments: None
!     ------------------

!     Method:
!     -------

!     Author:
!     -------
!      M. Janiskova - 96-05

!     Modifications:
!     --------------

!   ----------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA
USE YOMRIP   , ONLY : NSSSSS   ,RTIMST
USE YOMCST   , ONLY : RPI      ,RDAY     ,REA      ,REPSM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KST




!     ------------------------------------------------------------------
REAL_B :: PGEMU  (NPROMA )
REAL_B :: PGELAM (NPROMA )
REAL_B :: PMU0   (NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPR, ITIME, IZT, JROF, JSTEP, NFIN

!     LOCAL REAL SCALARS
REAL_B :: ZMU0, ZMXX, ZNUM, ZRCODEC, ZRCOVSR, ZRDECLI,&
          &ZREQTIM, ZRHGMT, ZRSIDEC, ZRSIVSR, ZRSOVR, &
          &ZRSTATI, ZRTIMTR, ZRWSOVR, ZTETA, ZTSTEP

#include "fctast.h"

ZTSTEP=900._JPRB
NFIN=NINT(86400._JPRB/ZTSTEP)

DO JROF=KST,KEND
  ZMU0=_ZERO_
  ZNUM=_ZERO_

  DO JSTEP=1,NFIN
    ITIME=NINT(ZTSTEP)
    IZT=ITIME*JSTEP
    ZRSTATI=REAL(IZT,JPRB)
    ZRTIMTR=RTIMST+ZRSTATI
    IPR=0
    ZRHGMT=REAL(MOD(NINT(ZRSTATI)+NSSSSS,NINT(RDAY)),JPRB)

    ZTETA=RTETA(ZRTIMTR)
    ZRDECLI=RDS(ZTETA)
    ZREQTIM=RET(ZTETA)
    ZRSOVR =ZREQTIM+ZRHGMT
    ZRWSOVR=ZRSOVR*_TWO_*RPI/RDAY

    ZRCODEC=COS(ZRDECLI)
    ZRSIDEC=SIN(ZRDECLI)

    ZRCOVSR=COS(ZRWSOVR)
    ZRSIVSR=SIN(ZRWSOVR)


!*       1.1   Astronomy.

    ZMXX=MAX( ZRSIDEC*PGEMU(JROF)&
     &-ZRCODEC*ZRCOVSR*SQRT(_ONE_-PGEMU(JROF)**2)&
     &*COS(PGELAM(JROF))&
     &+ZRCODEC*ZRSIVSR*SQRT(_ONE_-PGEMU(JROF)**2)&
     &*SIN(PGELAM(JROF))&
     &,_ZERO_)
    ZMU0=ZMU0+ZMXX
    IF (ZMXX /= _ZERO_) THEN
      ZNUM=ZNUM+1
    ENDIF

  ENDDO
  PMU0(JROF)=ZMU0/MAX(_ONE_,ZNUM)
ENDDO

RETURN
END SUBROUTINE CPPSOLAN
