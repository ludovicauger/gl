      SUBROUTINE EMISSAD(KNCHPF,KCHAN,KPROF,PEMS,KSAT)
C
C**** *EMISSAD*  AD OF SET UP SURFACE EMISS FOR *RT* CALCULATION.
C
C     PURPOSE.
C     --------
C          AD OF ROUTINE
C          TO SET UP SURFACE EMISSIVITIES FOR ALL CHANNELS AND ALL
C          PROFILES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *EMISSAD(KNCHPF,KCHAN,KPROF,PEMS,KSAT)*
C               *KNCHPF* - NUMBER OF CHANNELS*PROFS
C               *KCHAN*  - CHANNEL INDEX ARRAY
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *PEMS*   - INPUT SURFACE EMISSIVITIES (CHANS * PROFS).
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
C          12/8/92.  FOR VERSION 2.  MOVE INPUT TO ARGUMENT.
C          20/4/98   FOR VERSION 5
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
      DATA ZVPOL/0.5,0.0,0.0,0.0,0.0,1.0,0.0,1.0,0.0,1.0,
     & 0.0,0.0,0.0,0.0,0.0/
      DATA ZHPOL/0.5,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0,0.0,
     & 0.0,0.0,1.0,0.0,0.0/
      
C
C        2. PERFORM FASTEM AD CALCULATION IF REQUIRED.
C        -- ------- ------ -- ----------- -- ---------
C
 200  CONTINUE 
      DO 220 J = 1 , KNCHPF
           IPROF=KPROF(J)
           ICHAN=KCHAN(J)
           ISTYPE=NSTYP5(IPROF)
C If microwave call FASTEM if desired                      
           IF(MPOL(ICHAN,KSAT).GT.0 .AND. EMIS1(J).EQ.0.) THEN
                IF (ISTYPE.EQ.1) THEN
                   PCC = CZEN(IPROF)
                   PC2 = CZEN2(IPROF)
                   PS2 = SZEN2(IPROF)
C                
C GET SURFACE SKIN TEMPERATURE
                   PTS=0.0
                   PTS5=TS5(IPROF)
C GET WINDSPEED - 
                   U10MPS=0.0
                   U10MPS5=SURFW5(IPROF)
C GET AMSU FREQUENCY - CURRENTLY STORED IN FRQMSU(ICHAN-20,1)
                   FREQGHZ=FREQ(ICHAN,KSAT)
C SPLIT INTO V AND H
                   IPOL=MPOL(ICHAN,KSAT)+1
                   EVERT=(ZVPOL(1,IPOL)+ZVPOL(2,IPOL)*SNAD2(IPROF)+
     & ZVPOL(3,IPOL)*CNAD2(IPROF))*PEMS(J)
                   EHORZ=(ZHPOL(1,IPOL)+ZHPOL(2,IPOL)*SNAD2(IPROF)+
     & ZHPOL(3,IPOL)*CNAD2(IPROF))*PEMS(J)
C CALL FAST EMISSIVITY MODEL
                   CALL FASTEMAD(PTS, U10MPS, EVERT, EHORZ,PTS5,
     & U10MPS5)
                   SURFW(IPROF)=SURFW(IPROF)+U10MPS
                   TS(IPROF)=TS(IPROF)+PTS
               ELSE
C IF NOT SEA SURFACE THEN USE GRODY IN FUTURE FOR NOW SET AD to 0              
C                   ZB5=FREQ(ICHAN,KSAT)/EMSMW5(3,IPROF)
C                   ZA5=ZB5**EMSMW5(4,IPROF)
C                   ZC5=1./(1.+ZA5)
C                   EMSMW(1,IPROF)=EMSMW(1,IPROF)+PEMS(J)*ZC5        !
C                   EMSMW(2,IPROF)=EMSMW(2,IPROF)+PEMS(J)*ZC5*ZA5    !
C                   ZA=(EMSMW5(2,IPROF)-EMSMW5(1,IPROF))*ZC5*ZC5*PEMS(J)
C                   PEMS(J)=0.
C                   EMSMW(3,IPROF)=EMSMW(3,IPROF)+ZA*
C     *                    (-EMSMW5(4,IPROF)*ZA5/EMSMW5(3,IPROF))
C                   EMSMW(4,IPROF)=EMSMW(4,IPROF)+ZA*
C     *                    ZA5*ALOG(ZB5)
                    SURFW(IPROF)=0.
                    TS(IPROF)=0.
               ENDIF
           ENDIF
C
C     -----------------------------------------------------------------
C*         1.   SET UP SURFACE EMISSIVITIES.
C               --- -- ------- ------------
           EMIS(J) = EMIS(J) + PEMS(J) 
 220  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN 
      END




