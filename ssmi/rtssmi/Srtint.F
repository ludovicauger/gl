      SUBROUTINE SRTINT(KLAPF,KCHAN,KPROF,KSAT,JPCHAN,
     *PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,PTAU,PTAUS,
     *PRDUP,PRDDN,
     *PEMS,PB,PBA,PBS,PBDT,PBDTR,PFCLD)
C
C**** *RTINT* - PERFORMS INTEGRATION OF *RT* EQUATION IN RTTOV.
C
C     PURPOSE.
C     --------
C          TO PERFORM INTEGRATION OF RADIATIVE TRANSFER EQUATION
C          IN RTTOV SUITE, CALCULATING RADIANCES AND BRIGHTNESS
C          TEMPERATURES.
C
C**   INTERFACE.
C     ----------
C    *CALL*     *RTINT(KLAPF,KCHAN,KPROF,KSAT,JPCHAN,*
C    *PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,PTAU,PTAUS,     *
C    *PEMS,PB,PBA,PBS,PBDT,PBDTR,PFCLD)              *
C               *KLAPF* -  INPUT LENGTH OF ATMOSPHERIC PROFILE VECTOR
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KSAT* -   INPUT SATELLITE INDEX
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *PRD*   -  OUTPUT ARRAY OF RADIANCES
C               *PTB*  -   OUTPUT ARRAY OF BRIGHTNESS TEMPERATURES
C               *PRDOV* -  OUTPUT OVERCAST RADS FOR CLOUD AT EACH STD P LEVEL
C               *PRDO* -   OUTPUT OVERCAST RADS FOR GIVEN CLOUD-TOP PRESSURES
C               *PRDCL* -  OUTPUT CLEAR COLUMN RADIANCES
C               *PTBCL* -  OUTPUT CLEAR COLUMN BRIGHTNESS TEMPERATURES IN K
C               *PTAU*  -  INPUT TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANS*PROFS, STD PRESS LEVELS)
C               *PTAUS* -  INPUT TRANSMITTANCES FROM SURFACE TO SPACE
C               *PRDUP* -  OUTPUT ATMOSPHERIC CONTRIBUTION (UP) AT TOA
C               *PRDDN* -  OUTPUT ATMOSPHERIC CONTRIBUTION (DOWN) AT SURFACE
C               *PEMS* -   OUTPUT SURFACE EMISSIVITIES (CHANS*PROFS)
C               *PB*   -   OUTPUT PLANCK FUNCTIONS FOR TEMPERATURES PROFILES
C                          (CHANS*PROFS, STD PRESS LEVELS)
C               *PBA*  -   OUTPUT PLANCK FUNTIONS FOR SURFACE AIR TEMPERATURES
C               *PBS*  -   OUTPUT PLANCK FUNTIONS FOR SURFACE SKIN TEMPERATURES
C               *PBDT* -   OUTPUT: STORES UPWELLING RADIATION FROM ATMOSPHERE
C                          ABOVE EACH LEVEL.
C               *PBDTR* -  OUTPUT: STORES DOWNWELLING RADIATION AT EACH LEVEL
C                          FROM ATMOSPHERE ABOVE
C               *PFCLD* -  OUTPUT EFFECTIVE FRACTIONAL CLOUD COVER (CHANS*PROFS)
C          INPUT ALSO FROM *COMMON*S * /PRFVAR/, /IRCLD/.*
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          PLNCX:  CALCUATES PLANCK FUNCTIONS FOR ARRAY OF TEMPERATURES
C          EMISS:  SETS UP EMISSIVITY ARRAY FOR ALL CHANNELS*PROFILES
C          BRIGV:  CONVERTS RADIANCES TO BR. TEMPS FOR AN ARRAY OF
C                  CHANNELS*PROFILES.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        25/06/91.
C          L.PHALIPPOU    *ECMWF*        29/03/95.
C
C     MODIFICATIONS.
C     --------------
C          13/8/92.  FOR VERSION 2.  MOVE BIG ARRAYS OUT OF COMMON.
C          16/6/93.  RTATOV.
C          29/03/95. ADD ARRAYS FOR ATMOSPHERIC CONTRIBUTION ALONE
C                    AT THE TOA (UP) AND AT THE SURFACE LEVEL (DOWN)
C                    (L.P.)
C          27/08/98  LOOP OPTIMISATION (E. GERARD)
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sircld.h"
#include "Sprfvar.h"
#include "Ssurf.h"
#include "Scosmic.h"
C
      REAL PRD(*),PTB(*),PRDOV(JPCHPF,*),PRDO(*),PRDCL(*),PTBCL(*)
      REAL PRDUP(*),PRDDN(*)
      REAL PTAU(JPCHPF,*),PTAUS(*)
      REAL PEMS(*),PB(JPCHPF,*),PBA(*),PBS(*)
      REAL PBDT(JPCHPF,*),PBDTR(JPCHPF,KLAPF),PFCLD(*)
      INTEGER KCHAN(*),KPROF(*)
      REAL ZT(JPCHPF)
      REAL ZRDSKY(JPCHPF)
      DATA ZTAUMN/1.0E-8/
C
C     -----------------------------------------------------------------
C*         1.   SET UP PLANCK FUNCTIONS, ETC.
C               --- -- ------ ---------  ---
 100  CONTINUE
C 
C     Cosmic background
      DO 101 J=1,NCHAN
        JF=KCHAN(J)
        ZRDSKY(J)=RDSKY(JF,KSAT)
 101  CONTINUE
C
C*         1.1  CONVERT ALL TEMPERATURES TO PLANCK FUNCTIONS.
C
      DO 110 JLEV=1,KLAPF
           DO 105 J=1,NCHAN
                JCH=KPROF(J) 
                ZT(J)=TEMP(JLEV,JCH)
 105       CONTINUE
           CALL SPLNCX(PB(1,JLEV),KCHAN,ZT,JPCHAN,KSAT)
 110  CONTINUE
C               SURFACE AIR AND SKIN TEMPERATURES
      DO 115 J=1,NCHAN
           ZT(J)=TA(KPROF(J))
 115  CONTINUE
      CALL SPLNCX(PBA,KCHAN,ZT,JPCHAN,KSAT)
      DO 117 J=1,NCHAN
           ZT(J)=TS(KPROF(J))
 117  CONTINUE
      CALL SPLNCX(PBS,KCHAN,ZT,JPCHAN,KSAT)
C
C
C*         1.2  SET UP SURFACE EMISSIVITIES.
C
cc      CALL SEMISS(KCHAN,KPROF,JPCHAN,PEMS,KSAT)
      DO 120 J=1,NCHAN
        PEMS(J)=1.
 120  CONTINUE
C
C*         1.3  SET UP CLOUD FRACTIONAL COVERAGE
C               CURRENTLY: SAME FOR ALL IR CHANNELS, 0 FOR MW CHANNELS
C
      DO 130 J=1,NCHAN
           IF (KCHAN(J).LE.JPHIR.OR.KCHAN(J).GT.(JPHIR+JPMSU)) THEN
                PFCLD(J)=CLDF(KPROF(J))
           ELSE
                PFCLD(J)=0.
           ENDIF
 130  CONTINUE
C
C     -----------------------------------------------------------------
C*         2.   ATMOSPHERIC CONTRIBUTION.
C               ----------- ------------
 200  CONTINUE
C               LAYER ABOVE TOP PRESSURE LEVEL
      DO 210 J=1,NCHAN
           PBDT(J,1)=PB(J,1)*(1.-PTAU(J,1))      ! UPWARD
           PBDTR(J,1)=PBDT(J,1)/PTAU(J,1)        ! DOWNWARD
 210  CONTINUE
C               LAYERS BETWEEN STANDARD PRESSURE LEVELS
      DO 220 J=1,NCHAN
           DO 230 JLEV=2,KLAPF
                JLEV1=JLEV-1
                ZBDT=0.5*(PB(J,JLEV)+PB(J,JLEV1))*
     *                      (PTAU(J,JLEV1)-PTAU(J,JLEV))
                PBDT(J,JLEV)=PBDT(J,JLEV1)+ZBDT
                IF (PTAU(J,JLEV).GT.ZTAUMN) THEN
                     ZBDTR=PBDTR(J,JLEV1)+
     *                      ZBDT/(PTAU(J,JLEV)*PTAU(J,JLEV1))
                ELSE
                     ZBDTR=PBDTR(J,JLEV1)
                ENDIF
                PBDTR(J,JLEV)=ZBDTR
 230       CONTINUE
 220  CONTINUE
C               NEAR-SURFACE LAYER + ADD UPWARD AND DOWNWARD PARTS
      DO 240 J=1,NCHAN
           ILEV1=NLVSF(KPROF(J))-1
           IF (FRCPS(KPROF(J)).LT.0.) ILEV1=ILEV1+1
           ZBDT=0.5*(PBA(J)+PB(J,ILEV1))*(PTAU(J,ILEV1)-PTAUS(J))
           IF (PTAUS(J).GT.ZTAUMN) THEN
                ZBDTR=PBDTR(J,ILEV1)+ZBDT/(PTAU(J,ILEV1)*PTAUS(J))
           ELSE
                ZBDTR=PBDTR(J,ILEV1)
           ENDIF
           ZBDT=PBDT(J,ILEV1)+ZBDT
           PRDUP(J)=ZBDT
           PRDDN(J)=(ZBDTR+ZRDSKY(J))*PTAUS(J)  !ZBDTR needs to be *PTAUS(J) 
           PRDCL(J)=ZBDT+ZBDTR*(1.-PEMS(J))*PTAUS(J)*PTAUS(J)
 240  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   SURFACE CONTRIBUTION.
C               ------- ------------
 300  CONTINUE
      DO 310 J=1,NCHAN
           PRDCL(J)=PRDCL(J)+PEMS(J)*PTAUS(J)*PBS(J)
 310  CONTINUE
C           *** SOLAR REFLECTION BY SURFACE COULD BE ADDED HERE
C
C     -----------------------------------------------------------------
C*         4.   CALCULATE OVERCAST RADIANCES.
C               --------- -------- ---------
 400  CONTINUE
C
C*         4.1  ADD CLOUD EMISSION TO GIVE OVERCAST RADS AT ALL LEVELS.
C               (AND STORE THEM ALL FOR POSSIBLE USE OUTSIDE
C                RTTOV, E.G. IN CLOUD FIRST-GUESS ROUTINE.)
C
      DO 420 J=1,NCHAN
           DO 410 JLEV=1,KLAPF
                PRDOV(J,JLEV)=PBDT(J,JLEV)+PB(J,JLEV)*PTAU(J,JLEV)
 410       CONTINUE
 420  CONTINUE
C               *** THIS ASSUMES BLACK (NON-REFLECTIVE) CLOUD.
C                   NON-BLACK CLOUD COULD BE ADDED AT THIS POINT
C                   QUITE EASILY, INCLUDING REFLECTION OF
C                   DOWNWELLING RADIATION STORED IN BDTR.
C
C*         4.2  INTERPOLATE TO GIVEN CLOUD-TOP PRESSURES.
C
      DO 430 J=1,NCHAN
           IPROF=KPROF(J)
           ICLD=NLVCT(IPROF)
           ZFRAC=FRCPT(IPROF)
           PRDO(J)=PRDOV(J,ICLD)*(1.-ZFRAC)+PRDOV(J,ICLD-1)*ZFRAC
 430  CONTINUE
C
C     -----------------------------------------------------------------
C*         5.   CALCULATE (PARTLY) CLOUDY RADIANCES.
C               --------- -------- ------ ---------
 500  CONTINUE
      DO 510 J=1,NCHAN
           PRD(J)=PRDCL(J)*(1.-PFCLD(J))+PRDO(J)*PFCLD(J)
 510  CONTINUE
C
C     -----------------------------------------------------------------
C*         6.   CONVERT RADIANCES TO BRIGHTNESS TEMPERATURES.
C               ------- --------- -- ---------- ------------
 600  CONTINUE
      CALL SBRIGV(PTB,PRD,KCHAN,JPCHAN,KSAT)       !    CLOUDY
      CALL SBRIGV(PTBCL,PRDCL,KCHAN,JPCHAN,KSAT)     !    CLEAR
C
C     -----------------------------------------------------------------
C
      RETURN
      END



