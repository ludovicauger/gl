      SUBROUTINE RTTAUAD(KPROF,KNCHPF,OPDP,TAU,TAUSFC,
     * OPDP5,TAU5,TAUSF5,
     * NLEVS5,FRCPS5,FRACPS)
C
C**** *RTTAUAD* - AD OF CALCULATION OF TRANS ON LEVELS OF *RT* MODEL.
C
C     PURPOSE.
C     --------
C          AD OF ROUTINE TO
C          TO INTExRPOLATE OPTICAL DEPTHS ON TO LEVELS OF *RT* MODEL
C          (WHICH, AT PRESENT, ENTAILS ONLY SURFACE TRANSMITTANCE, AS
C          OTHER OPTICAL DEPTHS ARE ON *RT* LEVELS) AND TO CONVERT
C          OPTICAL DEPTHS TO TRANSMITTANCES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTAUAD(KPROF,KNCHPF,OPDP,TAU,TAUSFC,*
C                                    *OPDP5,TAU5,TAUSF5)*
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *OPDP*  -  OUTPUT AD OF OPDP5
C               *TAU*   -  INPUT AD OF TAU5
C               *TAUSFC* - INPUT AD OF TAUSF5
C               *OPDP5* -  INPUT OPTICAL DEPTH FROM PRESS LEVEL TO SPACE
C                          (CHANS * PROFILES USED, STD PRESS LEVELS)
C               *TAU5*  -  OUTPUT TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANNELS*PROFILES, STD PRESS LEVELS)
C               *TAUSF5* - OUTPUT TRANSMITTANCES FROM SURFACE TO SPACE
C          INPUT ALSO FROM *COMMON /SURF/ *.
C          ALSO PUTS OUTPUT IN *COMMON /SURFTL/ *.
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
C          04/03/92. JRE. CHANGE TO USE +VE OPTICAL DEPTH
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
C*         3.   CONVERT OPTICAL DEPTHS TO TRANSMITTANCES.
C               ------- ------- ------ -- --------------
 300  CONTINUE
      DO 320 JL=1,JPLEV
           DO 310 J=1,KNCHPF
                OPDP(J,JL)=-TAU5(J,JL)*TAU(J,JL)
 310       CONTINUE
 320  CONTINUE
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTH AND TRANSMITTANCE AT SURFACE.
C               --------- ------- ----- --- ------------- -- -------
 200  CONTINUE
      DO 210 J=1,KNCHPF
           IPF=KPROF(J)
           ISF=NLEVS5(IPF)
           ZA=-TAUSF5(J)*TAUSFC(J)
           OPDP(J,ISF)=OPDP(J,ISF)+(1.-FRCPS5(IPF))*ZA
           OPDP(J,ISF-1)=OPDP(J,ISF-1)+FRCPS5(IPF)*ZA
           FRACPS(IPF)=FRACPS(IPF)+(OPDP5(J,ISF-1)-OPDP5(J,ISF))*ZA
 210  CONTINUE
C
C     -----------------------------------------------------------------
C*         1.   INTERPOLATE OPTICAL DEPTHS TO *RT* MODEL LEVELS.
C               ----------- ------- ------ -- ---- ----- ------
 100  CONTINUE
C          NOT REQUIRED (YET).
C
C     -----------------------------------------------------------------
C
      RETURN
      END



