      SUBROUTINE RTTAUTL(KPROF,KNCHPF,OPDP,TAU,TAUSFC,
     * OPDP5,TAU5,TAUSF5,
     * NLEVS5,FRCPS5,FRACPS)
C
C**** *RTTAUTL* - TL OF CALCULATION OF TRANS ON LEVELS OF *RT* MODEL.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE TO
C          TO INTERPOLATE OPTICAL DEPTHS ON TO LEVELS OF *RT* MODEL
C          (WHICH, AT PRESENT, ENTAILS ONLY SURFACE TRANSMITTANCE, AS
C          OTHER OPTICAL DEPTHS ARE ON *RT* LEVELS) AND TO CONVERT
C          OPTICAL DEPTHS TO TRANSMITTANCES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTAUTL(KPROF,KNCHPF,OPDP,TAU,TAUSFC,*
C                                    *OPDP5,TAU5,TAUSF5)*
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *OPDP*  -  INPUT TL OF OPDP5
C               *TAU*   -  OUTPUT TL OF TAU5
C               *TAUSFC* - OUTPUT TL OF TAUSF5
C               *OPDP5* -  INPUT OPTICAL DEPTH FROM PRESS LEVEL TO SPACE
C                          (CHANS * PROFILES USED, STD PRESS LEVELS)
C               *TAU5*  -  OUTPUT TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANNELS*PROFILES, STD PRESS LEVELS)
C               *TAUSF5* - OUTPUT TRANSMITTANCES FROM SURFACE TO SPACE
C          ALSO TAKES INPUT FROM *COMMON /SURF/, /SURFTL/.*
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
C          13/08/92. FOR VERSION 2.  MOVE IO TO ARGUMENTS.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "optdeptl.h"
#include "transtl.h"
C
      INTEGER, INTENT(IN) :: KNCHPF
      INTEGER KPROF(KNCHPF),IPF,ISF
      REAL FRCPS5(JPPF)
      INTEGER NLEVS5(JPPF)
      REAL FRACPS(JPPF)
      REAL ZA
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
           ISF=NLEVS5(IPF)
           ZA=OPDP(J,ISF) + FRCPS5(IPF)*(OPDP(J,ISF-1)-OPDP(J,ISF))
     *                    + FRACPS(IPF)*(OPDP5(J,ISF-1)-OPDP5(J,ISF))
           TAUSFC(J)=-TAUSF5(J)*ZA
 210  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   CONVERT OPTICAL DEPTHS TO TRANSMITTANCES.
C               ------- ------- ------ -- --------------
 300  CONTINUE
      DO 320 JL=1,JPLEV
           DO 310 J=1,KNCHPF
                TAU(J,JL)=-TAU5(J,JL)*OPDP(J,JL)
 310       CONTINUE
 320  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



