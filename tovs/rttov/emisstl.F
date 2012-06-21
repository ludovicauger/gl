      SUBROUTINE EMISSTL(KNCHPF,KCHAN,KPROF,PEMS,KSAT)
C
C**** *EMISSTL* -  TL OF SET UP SURFACE EMISS FOR *RT* CALCULATION.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE
C          TO SET UP SURFACE EMISSIVITIES FOR ALL CHANNELS AND ALL
C          PROFILES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *EMISSTL(KNCHPF,KCHAN,KPROF,PEMS,KSAT)*
C               *KNCHPF* - NUMBER OF CHANNELS* PROFS
C               *KCHAN*  - CHANNEL INDEX ARRAY
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *PEMS*   - OUTPUT SURFACE EMISSIVITIES (CHANS * PROFS).
C               *KSAT*   - SATELLITE INDEX.
C             
C      ALSO TAKES INPUT FROM COMMONS  /PRFVARTL/, /SURFTL/ 
C        /EMISMW/,   /GRODY/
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
C          12.8.92.  FOR VERSION 2.  MOVE OUTPUT TO ARGUMENT.
C          08/7/98   FOR VERSION 5 MODIFIED TO INCLUDE CALL TO FASTEM
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfvartl.h"
#include "surftl.h"
#include "emismw.h"
#include "grody.h"
#include "msufrq.h"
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
      DO 120 J=1,KNCHPF 
           IPROF=KPROF(J)
           ICHAN=KCHAN(J)
           ISTYPE=NSTYP5(IPROF)
C
C-------------------------------------------------------------------
C        2. PERFORM FASTEM TL CALCULATION IF REQUIRED.
C        -- ------- ------ -- ----------- -- ---------
C
           IF(MPOL(ICHAN,KSAT).GT.0 .AND. EMIS1(J).EQ.0.) THEN
               IF (ISTYPE.EQ.1) THEN
                   PCC = CZEN(IPROF)
                   PC2 = CZEN2(IPROF)
                   PS2 = SZEN2(IPROF)
C GET SURFACE SKIN TEMPERATURE
                   PTS=TS(IPROF)
                   PTS5=TS5(IPROF)
C GET WINDSPEED - CURRENTLY STORED IN EMSMW(1,IPROF)
                   U10MPS=SURFW(IPROF)
                   U10MPS5=SURFW5(IPROF)
C GET AMSU FREQUENCY - CURRENTLY STORED IN FRQMSU(ICHAN-20,1)
                   FREQGHZ=FREQ(ICHAN,KSAT)
C CALL FAST EMISSIVITY MODEL
                    CALL FASTEMTL(PTS, U10MPS, EVERT, EHORZ,PTS5,
     & U10MPS5)
C COMBINE VERT AND HORZ INTO MIXED POLARISATION
                   IPOL=MPOL(ICHAN,KSAT)+1
                   PEMS(J)=EVERT*(ZVPOL(1,IPOL)+ZVPOL(2,IPOL)
     & *SNAD2(IPROF)+
     & ZVPOL(3,IPOL)*CNAD2(IPROF))+EHORZ*(ZHPOL(1,IPOL)+
     & ZHPOL(2,IPOL)*SNAD2(IPROF)+
     & ZHPOL(3,IPOL)*CNAD2(IPROF))
               ELSE
C IF NOT SEA SURFACE THEN USE GRODY IN FUTURE FOR NOW SET TL to 0
C                   ZB5=FREQ(ICHAN,KSAT)/EMSMW5(3,IPROF)
C                   ZA5=ZB5**EMSMW5(4,IPROF)
C                   ZC5=1./(1.+ZA5)
C                   ZA=(-EMSMW5(4,IPROF)*ZA5/EMSMW5(3,IPROF))*
C     & EMSMW(3,IPROF) + ZA5*ALOG(ZB5)*EMSMW(4,IPROF)
C                   PEMS(J)=EMSMW(1,IPROF)*ZC5 +
C     & EMSMW(2,IPROF)*ZA5*ZC5 +
C     &             ZA*(EMSMW5(2,IPROF)-EMSMW5(1,IPROF))*ZC5*ZC5
               ENDIF
           ENDIF
 120  CONTINUE 
C       
      RETURN 
      END
