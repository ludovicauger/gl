      SUBROUTINE SBRIGVK(PTB,PRAD,PTB5,PRAD5,KCHAN,JPCHAN,KSAT)
C
C**** *BRIGVK* -  K OF RADIANCE TO BRIGHTNESS TEMP IN MANY CHANNELS.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE
C          TO CONVERT AN ARRAY OF RADIANCES IN MANY CHANNELS
C          TO BRIGHTNESS TEMPERATURES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *BRIGVK(PTB,PRAD,PTB5,PRAD5,KCHAN,JPCHAN,KSAT)*
C               *PTB*   -  INPUT ARRAY OF K BRIGHTNESS TEMPS
C               *PRAD*  -  OUTPUT ARRAY OF K RADIANCES
C               *PTB5*  -  INPUT ARRAY OF BRIGHTNESS TEMPS
C               *PRAD5* -  INPUT ARRAY OF RADIANCES
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *JPCHAN* - INPUT NUMBER OF RADIANCES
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
C          12/8/92.  FOR VERSION 2.  ADD SAT INDEX.
C          17/6/93.  FOR RTATOV.  INCREMENT PRAD.
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Stovchn.h"
C
      REAL PRAD(*),PRAD5(*),PTB(*),PTB5(*)
      INTEGER KCHAN(*)
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE BRIGHTNESS TEMPERATURES.
C               --------- ---------- ------------
 100  CONTINUE
      DO 110 J=1,NCHAN
           ICHAN=KCHAN(J)
           ZT5=TC1(ICHAN,KSAT)+TC2(ICHAN,KSAT)*PTB5(J)
           ZTEFF=PTB(J)/TC2(ICHAN,KSAT)
           PTB(J)=0.
           PRAD(J)=PRAD(J)+(BCON1(ICHAN,KSAT)*ZT5**2/
     *       (PRAD5(J)*(BCON1(ICHAN,KSAT)+PRAD5(J))*
     *       BCON2(ICHAN,KSAT))) * ZTEFF
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



