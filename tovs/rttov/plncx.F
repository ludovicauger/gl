      SUBROUTINE PLNCX(PRAD,KCHAN,PTEMP,KNCHPF,KSAT)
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
C          *CALL* *PLNCX(PRAD,KCHAN,PTEMP,KNCHPF,KSAT)*
C               *PRAD*  -  OUTPUT ARRAY OF RADIANCES
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *PTEMP* -  INPUT ARRAY OF ATMOSPHERIC TEMPS (CHANS*PROFS)
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*   - INPUT SATELLITE INDEX.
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
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "tovchn.h"
C
      INTEGER, INTENT(IN) :: KNCHPF , KSAT
      REAL PRAD(KNCHPF),PTEMP(KNCHPF),ZTEFF
      INTEGER KCHAN(KNCHPF)
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE PLANCK FUNCTIONS.
C               --------- ------ ---------
 100  CONTINUE
      DO 110 J=1,KNCHPF
           ICHAN=KCHAN(J)
           ZTEFF=TC1(ICHAN,KSAT)+TC2(ICHAN,KSAT)*PTEMP(J)
           PRAD(J)=BCON1(ICHAN,KSAT)/(EXP(BCON2(ICHAN,KSAT)/ZTEFF)-1.)
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



