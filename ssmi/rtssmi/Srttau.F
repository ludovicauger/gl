      SUBROUTINE SRTTAU(KLAPF,KPROF,JPCHAN,POPDP,PTAU,PTAUS)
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
C          *CALL* *RTTAU(KLAPF,KPROF,JPCHAN,POPDP,PTAU,PTAUS)*
C               *KLAPF* -  INPUT LENGTH OF ATMOSPHERIC PROFILE VECTOR.
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *POPDP* -  INPUT OPTICAL DEPTH FROM PRESS LEVEL TO SPACE
C                          (CHANS * PROFILES USED, STD PRESS LEVELS)
C               *PTAU*  -  OUTPUT TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANNELS*PROFILES, STD PRESS LEVELS)
C               *PTAUS*  - OUTPUT TRANSMITTANCES FROM SURFACE TO SPACE
C          ALSO TAKES INPUT FROM *COMMON /SSURF/ *.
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
C          16/06/93. FOR RTATOV.
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Ssurf.h"
C
      REAL POPDP(JPCHPF,*)
      REAL PTAU(JPCHPF,*),PTAUS(*)
      INTEGER KPROF(*)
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
      DO 210 J=1,NCHAN
           IPF=KPROF(J)
           ISF=NLVSF(IPF)
           ZA=POPDP(J,ISF)+FRCPS(IPF)*(POPDP(J,ISF-1)-POPDP(J,ISF))
           PTAUS(J)=EXP(-ZA)
 210  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   CONVERT OPTICAL DEPTHS TO TRANSMITTANCES.
C               ------- ------- ------ -- --------------
 300  CONTINUE
      DO 310 J=1,NCHAN
           DO 320 JL=1,KLAPF
                PTAU(J,JL)=EXP(-POPDP(J,JL))
 320       CONTINUE
 310  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



