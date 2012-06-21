      SUBROUTINE SRTTAUK(KLAPF,KPROF,JPCHAN,POPDP,PTAU,PTAUS,
     *                                POPDP5,PTAU5,PTAUS5)
C
C**** *RTTAUK* - K OF CALCULATION OF TRANS ON LEVELS OF *RT* MODEL.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE TO
C          TO INTERPOLATE OPTICAL DEPTHS ON TO LEVELS OF *RT* MODEL
C          (WHICH, AT PRESENT, ENTAILS ONLY SURFACE TRANSMITTANCE, AS
C          OTHER OPTICAL DEPTHS ARE ON *RT* LEVELS) AND TO CONVERT
C          OPTICAL DEPTHS TO TRANSMITTANCES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTAUK(KLAPF,KPROF,JPCHAN,POPDP,PTAU,PTAUS,*
C                                    *POPDP5,PTAU5,PTAUSF5)*
C               *KLAPF* -  INPUT LENGTH OF ATMOSPHERIC PROFILE VECTOR.
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *POPDP*  - OUTPUT K OF OPDP5
C               *PTAU*   - INPUT K OF TAU5
C               *PTAUS* -  INPUT K OF TAUSF5
C               *POPDP5* - INPUT OPTICAL DEPTH FROM PRESS LEVEL TO SPACE
C                          (CHANS * PROFILES USED, STD PRESS LEVELS)
C               *PTAU5*  - OUTPUT TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANNELS*PROFILES, STD PRESS LEVELS)
C               *PTAUS5* - OUTPUT TRANSMITTANCES FROM SURFACE TO SPACE
C          INPUT ALSO FROM *COMMON /SSURF/ *.
C          ALSO PUTS OUTPUT IN *COMMON /SSURFK/ *.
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
C          04/03/92. JRE. CHANGE TO USE +VE OPTICAL DEPTHS.
C          13/08/92. FOR VERSION 2.  MOVE IO TO ARGUMENTS.
C          16/06/93. FOR RTATOV.
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Ssurfk.h"
C
      REAL POPDP(JPCHPF,*)
      REAL PTAU(JPCHPF,*),PTAUS(*)
      REAL POPDP5(JPCHPF,*)
      REAL PTAU5(JPCHPF,*),PTAUS5(*)
      INTEGER KPROF(*)
C
C     -----------------------------------------------------------------
C*         3.   CONVERT OPTICAL DEPTHS TO TRANSMITTANCES.
C               ------- ------- ------ -- --------------
 300  CONTINUE
      DO 310 J=1,NCHAN
           DO 320 JL=1,KLAPF
                POPDP(J,JL)=POPDP(J,JL)-PTAU5(J,JL)*PTAU(J,JL)
                PTAU(J,JL)=0.
 320       CONTINUE
 310  CONTINUE
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTH AND TRANSMITTANCE AT SURFACE.
C               --------- ------- ----- --- ------------- -- -------
 200  CONTINUE
      DO 210 J=1,NCHAN
           IPF=KPROF(J)
           ISF=NLVSF5(IPF)
           ZA=-PTAUS5(J)*PTAUS(J)
           PTAUS(J)=0.
           POPDP(J,ISF)=POPDP(J,ISF)+(1.-FRCPS5(IPF))*ZA
           POPDP(J,ISF-1)=POPDP(J,ISF-1)+FRCPS5(IPF)*ZA
           FRCPS(J)=FRCPS(J)+(POPDP5(J,ISF-1)-POPDP5(J,ISF))*ZA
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



