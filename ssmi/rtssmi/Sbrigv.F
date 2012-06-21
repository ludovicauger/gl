      SUBROUTINE SBRIGV(PTB,PRAD,KCHAN,JPCHAN,KSAT)
C
C**** *BRIGV* -  RADIANCE TO BRIGHTNESS TEMPERATURE IN MANY CHANNELS.
C
C     PURPOSE.
C     --------
C          TO CONVERT AN ARRAY OF RADIANCES IN MANY CHANNELS
C          TO BRIGHTNESS TEMPERATURES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *BRIGV(PTB,PRAD,KCHAN,JPCHAN,KSAT)*
C               *PTB*   -  OUTPUT ARRAY OF BRIGHTNESS TEMPERATURES
C               *PRAD*  -  INPUT ARRAY OF RADIANCES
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
C          8/12/92.  FOR VERSION 2.  ADD SAT INDEX.
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Stovchn.h"
C
      REAL PRAD(*),PTB(*)
      INTEGER KCHAN(*)
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE BRIGHTNESS TEMPERATURES.
C               --------- ---------- ------------
 100  CONTINUE
      DO 110 J=1,NCHAN
           ICHAN=KCHAN(J)
           ZTEFF=BCON2(ICHAN,KSAT)/ALOG(1.+BCON1(ICHAN,KSAT)/PRAD(J))
           PTB(J)=(ZTEFF-TC1(ICHAN,KSAT))/TC2(ICHAN,KSAT)
 110  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



