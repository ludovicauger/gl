      SUBROUTINE SPLNCX(PRAD,KCHAN,PTEMP,JPCHAN,KSAT)
C
C**** *PLNCX* -  ATMOSPHERIC TEMPS TO PLANCK FUNCTIONS IN MANY CHANNELS.
C
C     PURPOSE.
C     --------
C          TO CONVERT AN ARRAY OF ATMOSPHERIC TEMPERATURES
C          TO PLANCK FUNCTIONS IN MANY CHANNELS
C
C**   INTERFACE.
C     ----------
C          *CALL* *PLNCX(PRAD,KCHAN,PTEMP,JPCHAN,KSAT)*
C               *PRAD*  -  OUTPUT ARRAY OF RADIANCES
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *PTEMP* -  INPUT ARRAY OF ATMOSPHERIC TEMPS (CHANS*PROFS)
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *KSAT*   - INPUT SATELLITE INDEX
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
C          12/8/92.  FOR VERSION 2.  INPUT SATELLITE INDEX AND TEMPS
C                    AS VECTOR OF (CHANS*PROFS).
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Stovchn.h"
C
      REAL PRAD(*),PTEMP(*)
      INTEGER KCHAN(*)
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE PLANCK FUNCTIONS.
C               --------- ------ ---------
 100  CONTINUE
      DO 110 I=1,NCHAN
          ICHAN=KCHAN(I)
          ZTEFF=TC1(ICHAN,KSAT)+TC2(ICHAN,KSAT)*PTEMP(I)
          PRAD(I)=BCON1(ICHAN,KSAT)/(EXP(BCON2(ICHAN,KSAT)/ZTEFF)-1.)
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END

