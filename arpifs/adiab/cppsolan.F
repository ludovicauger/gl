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


      USE YOMDIM   , ONLY : NPROMA
      USE YOMRIP   , ONLY : NSSSSS   ,RTIMST
      USE YOMCST   , ONLY : RPI      ,RDAY     ,REA      ,REPSM

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------
      REAL PGEMU  (NPROMA )
      REAL PGELAM (NPROMA )
      REAL PMU0   (NPROMA)
#include "fctast.h"

      ZTSTEP=900.
      NFIN=NINT(86400./ZTSTEP)

      DO JROF=KST,KEND
        ZMU0=0.
        ZNUM=0.

        DO JSTEP=1,NFIN     
          ITIME=NINT(ZTSTEP)
          IZT=ITIME*JSTEP
          ZRSTATI=REAL(IZT)
          ZRTIMTR=RTIMST+ZRSTATI
          IPR=0
          ZRHGMT=REAL(MOD(NINT(ZRSTATI)
     &         +NSSSSS,NINT(RDAY)))

          ZTETA=RTETA(ZRTIMTR)
          ZRDECLI=RDS(ZTETA)
          ZREQTIM=RET(ZTETA)
          ZRSOVR =ZREQTIM+ZRHGMT
          ZRWSOVR=ZRSOVR*2.*RPI/RDAY

          ZRCODEC=COS(ZRDECLI)
          ZRSIDEC=SIN(ZRDECLI)

          ZRCOVSR=COS(ZRWSOVR)
          ZRSIVSR=SIN(ZRWSOVR)


!*       1.1   Astronomy.

          ZMXX=MAX( ZRSIDEC*PGEMU(JROF)
     &        -ZRCODEC*ZRCOVSR*SQRT(1.-PGEMU(JROF)**2)
     &        *COS(PGELAM(JROF))
     &        +ZRCODEC*ZRSIVSR*SQRT(1.-PGEMU(JROF)**2)
     &        *SIN(PGELAM(JROF))
     &        ,0.)
          ZMU0=ZMU0+ZMXX
          IF (ZMXX.NE.0.) THEN
            ZNUM=ZNUM+1 
          ENDIF

        ENDDO
        PMU0(JROF)=ZMU0/MAX(1.,ZNUM)
      ENDDO

      RETURN
      END SUBROUTINE CPPSOLAN
