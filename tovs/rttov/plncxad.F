      SUBROUTINE PLNCXAD(PRAD,KCHAN,PTEMP,PRAD5,PTEMP5,KNCHPF,KSAT)
C
C**** *PLNCXAD* -  AD OF ATMOS TEMPS TO PLANCK FUNCTIONS IN MANY CHANNELS.
C
C     PURPOSE.
C     --------
C          AD OF ROUTINE TO
C          TO CONVERT AN ARRAY OF ATMOSPHERIC TEMPERATURES
C          TO PLANCK FUNCTIONS IN MANY CHANNELS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PLNCXAD(PRAD,KCHAN,PTEMP,PRAD5,PTEMP5,KNCHPF,KSAT)*
C               *PRAD*  -  INPUT ARRAY OF AD OF RADIANCES
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *PTEMP* -  OUTPUT ARRAY OF AD OF ATMOSPHERIC TEMPS
C               *PRAD5* -  INPUT ARRAY OF RADIANCES
C               *PTEMP5* - INPUT ARRAY OF ATMOSPHERIC TEMPS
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
      INTEGER, INTENT(IN) :: KNCHPF, KSAT
      REAL PRAD(KNCHPF),PTEMP(KNCHPF),PRAD5(KNCHPF),PTEMP5(KNCHPF)
      REAL ZTEMP(KNCHPF),ZT5
      INTEGER KCHAN(KNCHPF),ICHAN
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE PLANCK FUNCTIONS.
C               --------- ------ ---------
 100  CONTINUE
      DO 110 J=1,KNCHPF
           ICHAN=KCHAN(J)
           ZT5=TC1(ICHAN,KSAT)+TC2(ICHAN,KSAT)*PTEMP5(J)
           ZTEMP(J)=
     *        (PRAD5(J)*(PRAD5(J)+BCON1(ICHAN,KSAT))*BCON2(ICHAN,KSAT)/
     *        (BCON1(ICHAN,KSAT)*ZT5**2)) * TC2(ICHAN,KSAT) * PRAD(J)
 110  CONTINUE
      DO 120 J=1,KNCHPF
           PTEMP(J)=PTEMP(J)+ZTEMP(J)
 120  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



