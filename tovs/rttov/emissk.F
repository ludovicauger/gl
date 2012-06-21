      SUBROUTINE EMISSK(KCHAN,KPROF,KNCHPF,PEMS)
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
C          *CALL* *EMISSK(KCHAN,KPROF,KNCHPF,PEMS)*
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *PEMS*   - INPUT SURFACE EMISSIVITIES (CHANS * PROFS).
C          ALSO TAKES INPUT FROM *COMMON//SURFK/ *.
C          PUTS OUTPUT IN *COMMON/PRFVARK/ *.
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
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "emisir.h"
#include "prfvark.h"
#include "surfk.h"
C
      REAL PEMS(*)
      INTEGER KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         1.   SET UP SURFACE EMISSIVITIES.
C               --- -- ------- ------------
 100  CONTINUE
      DO 110 J=1,KNCHPF
           ICHAN=KCHAN(J)
           IPROF=KPROF(J)
           ISTYPE=NSTYP5(IPROF)                                  !
           IF (ICHAN.GT.JPHIR.AND.ICHAN.LE.(JPHIR+JPMSU)) THEN   !
                EMSMW(1,J)=PEMS(J)                               !
           ENDIF
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



