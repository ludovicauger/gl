      SUBROUTINE BRIGVTL(PTB,PRAD,PTB5,PRAD5,KCHAN,KNCHPF,KSAT)
C
C**** *BRIGVTL* -  TL OF RADIANCE TO BRIGHTNESS TEMP IN MANY CHANNELS.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE
C          TO CONVERT AN ARRAY OF RADIANCES IN MANY CHANNELS
C          TO BRIGHTNESS TEMPERATURES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *BRIGVTL(PTB,PRAD,PTB5,PRAD5,KCHAN,KNCHPF,KSAT)*
C               *PTB*   -  OUTPUT ARRAY OF TL BRIGHTNESS TEMPS
C               *PRAD*  -  INPUT ARRAY OF TL RADIANCES
C               *PTB5*  -  INPUT ARRAY OF BRIGHTNESS TEMPS
C               *PRAD5* -  INPUT ARRAY OF RADIANCES
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*   - SATELLITE INDEX.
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
C          12.8.92.  FOR VERSION 2.  ADD SAT INDEX.
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "tovchn.h"
C
      REAL PRAD(KNCHPF),PRAD5(KNCHPF),PTB(KNCHPF),PTB5(KNCHPF),ZTEFF
      INTEGER KCHAN(KNCHPF),KSAT,ICHAN,KNCHPF
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE BRIGHTNESS TEMPERATURES.
C               --------- ---------- ------------
 100  CONTINUE
      DO 110 J=1,KNCHPF
           ICHAN=KCHAN(J)
           ZT5=TC1(ICHAN,KSAT)+TC2(ICHAN,KSAT)*PTB5(J)
           ZTEFF=(BCON1(ICHAN,KSAT)*ZT5**2/
     *           (PRAD5(J)*(BCON1(ICHAN,KSAT)+PRAD5(J))*
     *           BCON2(ICHAN,KSAT))) * PRAD(J)
           PTB(J)=ZTEFF/TC2(ICHAN,KSAT)
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



