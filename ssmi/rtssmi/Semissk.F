      SUBROUTINE SEMISSK(KCHAN,KPROF,JPCHAN,PEMS,KSAT)
C
C**** *EMISSK* -  K OF SET UP SURFACE EMISS FOR *RT* CALCULATION.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE
C          TO SET UP SURFACE EMISSIVITIES FOR ALL CHANNELS AND ALL
C          PROFILES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *EMISSK(KCHAN,KPROF,JPCHAN,PEMS,KSAT)*
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *PEMS*   - INPUT K OF SURFACE EMISSIVITIES (CHANS * PROFS).
C               *KSAT*   - SATELLITE INDEX.
C          ALSO TAKES INPUT FROM *COMMON/S/SURFK/ *.
C          PUTS OUTPUT IN *COMMON/SPRFVARK/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        6/12/90.
C
C     MODIFICATIONS.
C     --------------
C          12/8/92.  FOR VERSION 2.  MOVE INPUT TO ARGUMENT.
C          19/5/93.  RTATOV.
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Semisir.h"
#include "Smsufrq.h"
#include "Sprfvark.h"
#include "Ssurfk.h"
C
      REAL PEMS(*)
      INTEGER KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         1.   SET UP SURFACE EMISSIVITIES.
C               --- -- ------- ------------
 100  CONTINUE
      DO 110 J=1,NCHAN
           ICHAN=KCHAN(J)
           IPROF=KPROF(J)
           ISTYPE=NSTYP5(IPROF)                                  !
           IF (ICHAN.GT.JPHIR.AND.ICHAN.LE.(JPHIR+JPMSU)) THEN   !
                ZB5=FRQMSU(ICHAN-JPHIR,KSAT)/EMSMW5(3,IPROF)
                ZA5=ZB5**EMSMW5(4,IPROF)
                ZC5=1./(1.+ZA5)
                EMSMW(1,J)=EMSMW(1,J)+PEMS(J)*ZC5        !
                EMSMW(2,J)=EMSMW(2,J)+PEMS(J)*ZC5*ZA5    !
                ZA=(EMSMW5(2,IPROF)-EMSMW5(1,IPROF))*ZC5*ZC5*PEMS(J)
                PEMS(J)=0.
                EMSMW(3,J)=EMSMW(3,J)+ZA*
     *                     (-EMSMW5(4,IPROF)*ZA5/EMSMW5(3,IPROF))
                EMSMW(4,J)=EMSMW(4,J)+ZA*
     *                     ZA5*ALOG(ZB5)
           ENDIF
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



