      SUBROUTINE RTTAU(KPROF,KNCHPF,OPDP,TAU,TAUSFC,NLEVSF,FRACPS)
C
C**** *RTTAU* - CALCULATE TRANSMITTANCE ON LEVELS OF *RT* MODEL.
C
C     PURPOSE.
C     --------
C          TO INTERPOLATE OPTICAL DEPTHS ON TO LEVELS OF *RT* MODEL
C          (WHICH, AT PRESENT, ENTAILS ONLY SURFACE TRANSMITTANCE, AS
C          OTHER OPTICAL DEPTHS ARE ON *RT* LEVELS) AND TO CONVERT
C          OPTICAL DEPTHS TO TRANSMITTANCES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTAU(KPROF,KNCHPF,OPDP,TAU,TAUSFC)*
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *OPDP*  -  INPUT OPTICAL DEPTH FROM PRESS LEVEL TO SPACE
C                          (CHANS * PROFILES USED, STD PRESS LEVELS)
C               *TAU*   -  OUTPUT TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANNELS*PROFILES, STD PRESS LEVELS)
C               *TAUSFC* - OUTPUT TRANSMITTANCES FROM SURFACE TO SPACE
C          ALSO TAKES INPUT FROM *COMMON /SURF/ *.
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
C          04/03/92. JRE. CHANGE TO USE +VE OPTICAL DEPTHS
C          13/08/92. FOR VERSION 2.  MOVE IO TO ARGUMENTS
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "optdep.h"
#include "trans.h"
C
      INTEGER, INTENT(IN) :: KNCHPF
      INTEGER KPROF(KNCHPF)
      REAL FRACPS(JPPF)
      INTEGER NLEVSF(JPPF)
C
C     -----------------------------------------------------------------
C*         1.   INTERPOLATE OPTICAL DEPTHS TO *RT* MODEL LEVELS.
C               ----------- ------- ------ -- ---- ----- ------
 100  CONTINUE
C          NOT REQUIRED (YET), EXCEPT FOR ...
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTH AND TRANSMITTANCE AT SURFACE.
C               --------- ------- ----- --- ------------- -- -------
 200  CONTINUE
      DO 210 J=1,KNCHPF
           IPF=KPROF(J)
           ISF=NLEVSF(IPF)
           ZA=OPDP(J,ISF)+FRACPS(IPF)*(OPDP(J,ISF-1)-OPDP(J,ISF))
           TAUSFC(J)=EXP(-ZA)
 210  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   CONVERT OPTICAL DEPTHS TO TRANSMITTANCES.
C               ------- ------- ------ -- --------------
 300  CONTINUE
      DO 320 JL=1,JPLEV
           DO 310 J=1,KNCHPF
                TAU(J,JL)=EXP(-OPDP(J,JL))
 310       CONTINUE
 320  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



