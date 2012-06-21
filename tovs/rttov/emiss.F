      SUBROUTINE EMISS(KNCHPF,KCHAN,KPROF,PEMS,KSAT)
C
C**** *EMISS* -  SET UP SURFACE EMISSIVITY FOR *RT* CALCULATION.
C
C     PURPOSE.
C     --------
C          TO SET UP SURFACE EMISSIVITIES FOR ALL CHANNELS AND ALL
C          PROFILES AND COMPUTE MICROWAVE IF DESIRED
C
C**   INTERFACE.
C     ----------
C          *CALL* *EMISS(KNCHPF,KCHAN,KPROF,PEMS,KSAT)*
C               *KNCHPF* - NUMBER OF CHANNELS*PROFILES
C               *KCHAN*  - CHANNEL INDEX ARRAY
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *PEMS*   - OUTPUT SURFACE EMISSIVITIES (CHANS * PROFS).
C               *KSAT*   - SATELLITE INDEX.
C          ALSO TAKES INPUT FROM *COMMON*S *  /PRFVAR/, /SURF/ *.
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
C          ECMWF TECH MEM 176 + FASTEM REPORT
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        6/12/90.
C
C     MODIFICATIONS.
C     --------------
C          12/8/92.  FOR VERSION 2.  MOVE OUTPUT TO ARGUMENT.
C          22/4/98   FOR VERSION 5 MODIFIED FOR EXTERNAL SPECIFIIED EMISSIVITY
C          30/4/98   FOR VERSION 5 MODIFIED TO INCLUDE CALL TO FASTEM
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfvar.h"
#include "surf.h"
#include "emismw.h"
#include "msufrq.h"
#include "grody.h"
#include "geopth.h"
C
      REAL PEMS(KNCHPF),ZVPOL(3,5),ZHPOL(3,5)
      INTEGER KCHAN(KNCHPF),KPROF(KNCHPF)
C ZVPOL AND ZHPOL TELL EMISS HOW MUCH V AND H POL TO USE
      DATA ZVPOL/0.5,0.0,0.0,0.0,0.0,1.0,0.0,1.0,0.0,1.0,
     & 0.0,0.0,0.0,0.0,0.0/
      DATA ZHPOL/0.5,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0,0.0,
     & 0.0,0.0,1.0,0.0,0.0/
C
C     -----------------------------------------------------------------
C*         1.   SET UP SURFACE EMISSIVITIES.
C               --- -- ------- ------------
 100  CONTINUE
      PEMS(1:KNCHPF)=EMIS(1:KNCHPF)
      EMIS1(1:KNCHPF)=EMIS(1:KNCHPF)
      DO 120 J=1,KNCHPF
           ICHAN=KCHAN(J)
           IPROF=KPROF(J)
           ISTYPE=NSTYPE(IPROF)
C
C-------------------------------------------------------------------
C        2. PERFORM FASTEM CALCULATION IF REQUIRED.
C        -- ------- ------ ----------- -- ---------
C
           IF(MPOL(ICHAN,KSAT).GT.0 .AND. EMIS1(J).EQ.0.) THEN
               IF (ISTYPE.EQ.1) THEN
                   PCC = CZEN(IPROF)
                   PC2 = CZEN2(IPROF)
                   PS2 = SZEN2(IPROF)
C GET SURFACE SKIN TEMPERATURE
                   PTS=TS(IPROF)
C GET WINDSPEED
                   U10MPS=SURFW(IPROF)
C GET AMSU FREQUENCY 
                   FREQGHZ=FREQ(ICHAN,KSAT)
C CALL FAST EMISSIVITY MODEL
                   CALL FASTEM(PTS, U10MPS, EVERT, EHORZ)
                   IPOL=MPOL(ICHAN,KSAT)+1
                   PEMS(J)=EVERT*(ZVPOL(1,IPOL)+ZVPOL(2,IPOL)
     & *SNAD2(IPROF)+
     & ZVPOL(3,IPOL)*CNAD2(IPROF))+EHORZ*(ZHPOL(1,IPOL)+
     & ZHPOL(2,IPOL)*SNAD2(IPROF)+
     & ZHPOL(3,IPOL)*CNAD2(IPROF))
               ELSE
C IF NOT SEA SURFACE USE GRODY FORMULA IN FUTURE FOR NOW SET TO 0.9
C                   ZA=(FREQ(ICHAN,KSAT)/RGRODY(3,IPROF))**
C     *              RGRODY(4,IPROF)
C                   PEMS(J)=(RGRODY(1,IPROF)+RGRODY(2,IPROF)*ZA)/(1.+ZA)
                 PEMS(J) = 0.9
               ENDIF
           ENDIF
 120  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END
