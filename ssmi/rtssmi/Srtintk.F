      SUBROUTINE SRTINTK(KLAPF,KCHAN,KPROF,KSAT,JPCHAN,
     *PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,PTAU,PTAUS,
     *PRDUP,PRDDN,
     *PEMS,PB,PBA,PBS,PBDT,PBDTR,PFCLD,
     *PRD5,PTB5,PRDOV5,PRDO5,PRDCL5,PTBCL5,PTAU5,PTAUS5,
     *PRDUP5,PRDDN5,
     *PEMS5,PB5,PBA5,PBS5,PBDT5,PBDTR5,PFCLD5)
C
C**** *RTINTK* - K OF INTEGRATION OF *RT* EQUATION IN RTTOV.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE TO
C          TO PERFORM INTEGRATION OF RADIATIVE TRANSFER EQUATION
C          IN RTTOV SUITE, CALCULATING RADIANCES AND BRIGHTNESS
C          TEMPERATURES.
C
C**   INTERFACE.
C     ----------
C    *CALL*     *RTINTK(KLAPF,KCHAN,KPROF,KSAT,JPCHAN, *
C    *PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,PTAU,PTAUS,        *
C    *PEMS,PB,PBA,PBS,PBDT,PBDTR,PFCLD,                 *
C    *PRD5,PTB5,PRDOV5,PRDO5,PRDCL5,PTBCL5,PTAU5,PTAUS5,*
C    *PEMS5,PB5,PBA5,PBS5,PBDT5,PBDTR5,PFCLD5)          *
C               *KLAPF* -  INPUT LENGTH OF ATMOSPHERIC PROFILE VECTOR
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KSAT* -   INPUT SATELLITE INDEX
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *PRD*   -  INPUT K OF PRD5
C               *PTB*  -   INPUT K OF PTB5
C               *PRDOV* -  INPUT K OF PRDOV5
C               *PRDO* -   INPUT K OF PRDO5
C               *PRDCL* -  INPUT K OF PRDCL5
C               *PTBCL* -  INPUT K OF PTBCL5
C               *PTAU*  -  OUTPUT K OF PTAU5
C               *PTAUS* -  OUTPUT K OF PTAUS5
C               *PRDUP* -  OUTPUT ATMOSPHERIC CONTRIBUTION (UP) AT TOA
C               *PRDDN* -  OUTPUT ATMOSPHERIC CONTRIBUTION (DOWN) AT SURFACE
C               *PEMS* -   INPUT  K OF PEMS5
C               *PB*   -   INPUT K OF PB5
C               *PBA*  -   INPUT K OF PBA5
C               *PBS*  -   INPUT K OF PBS5
C               *PBDT* -   INPUT K OF PDBT5
C               *PBDTR* -  INPUT K OF PBDTR5
C               *PFCLD* -  INPUT K OF PFCLD5
C               *PRD5*  -  INPUT ARRAY OF RADIANCES
C               *PTB5* -   INPUT ARRAY OF BRIGHTNESS TEMPERATURES
C               *PRDOV5* - INPUT OVERCAST RADS FOR CLOUD AT EACH STD P LEVEL
C               *PRDO5* -  INPUT OVERCAST RADS FOR GIVEN CLOUD-TOP PRESSURES
C               *PRDCL5* - INPUT CLEAR COLUMN RADS
C               *PTBCL5* - INPUT CLEAR COLUMN BRIGHTNESS TEMPS IN K
C               *PTAU5* -  INPUT TRANSMITTANCES FROM EACH LEVEL TO SPACE
C               *PTAUS5* - INPUT TRANSMITTANCES FROM SURFACE TO SPACE
C               *PRDUP5* - INPUT ATMOSPHERIC CONTRIBUTION (UP) AT TOA
C               *PRDDN5* - INPUT ATMOSPHERIC CONTRIBUTION (DOWN) AT SURFACC                          (CHANS*PROFS, STD PRESS LEVELS)
C               *PEMS5* -  INPUT SURFACE EMISSIVITIES (CHANS*PROFS)
C               *PB5*  -   INPUT PLANCK FUNCTIONS FOR TEMPERATURES PROFILES
C                          (CHANS*PROFS, STD PRESS LEVELS)
C               *PBA5* -   INPUT PLANCK FUNTIONS FOR SURFACE AIR TEMPERATURES
C               *PBS5* -   INPUTPLANCK FUNTIONS FOR SURFACE SKIN TEMPERATURES
C               *PBDT5* -  INPUT: STORES UPWELLING RADIATION FROM ATMOSPHERE
C                          ABOVE EACH LEVEL.
C               *PBDTR5* - INPUT: STORES DOWNWELLING RADIATION AT EACH LEVEL
C                          FROM ATMOSPHERE ABOVE
C               *PFCLD5* - INPUT EFFECTIVE FRACTIONAL CLOUD COVER (CHANS*PROFS)
C          INPUT ALSO FROM *COMMON*S * /PRFVAR/, /IRCLD/,*
C          OUTPUT TO *COMMON*S * /PRFVARTL/, /IRCLDTL/,*
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          PLNCXK:  CALCULATES K OF PLANCK FUNCS FOR ARRAY OF TEMPS
C          EMISSK:  K OF SET-UP OF EMISS ARRAY FOR ALL CHANS*PROFS
C          BRIGVK:  K OF CONVERSION OF RADS TO BR. TEMPS FOR AN ARRAY
C                    OF CHANNELS*PROFILES.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        25/06/91.
C          L.PHALIPPOU    *ECMWF*        11/05/95.
C
C     MODIFICATIONS.
C     --------------
C          04/09/92. FOR VERSION 2.  MOVE BIG ARRAYS OUT OF COMMON.
C          16/6/93.  RTATOV.
C          27/08/98  LOOP OPTIMISATION (E. GERARD)
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sircldk.h"
#include "Sprfvark.h"
#include "Ssurfk.h"
#include "Scosmic.h"
C
      REAL PRD(*),PTB(*),PRDOV(JPCHPF,*),PRDO(*),PRDCL(*),PTBCL(*)
      REAL PTAU(JPCHPF,*),PTAUS(*)
      REAL PRDUP(*),PRDDN(*)
      REAL PEMS(*),PB(JPCHPF,*),PBA(*),PBS(*)
      REAL PBDT(JPCHPF,*),PBDTR(JPCHPF,*),PFCLD(*)
      REAL PRD5(*),PTB5(*),PRDOV5(JPCHPF,*),PRDO5(*),PRDCL5(*),PTBCL5(*)
      REAL PTAU5(JPCHPF,*),PTAUS5(*)
      REAL PRDUP5(*),PRDDN5(*)
      REAL PEMS5(*),PB5(JPCHPF,*),PBA5(*),PBS5(*)
      REAL PBDT5(JPCHPF,*),PBDTR5(JPCHPF,*),PFCLD5(*)
      INTEGER KCHAN(*),KPROF(*)
      REAL ZT(JPCHPF,JPLAPF),ZT5(JPCHPF,JPLAPF)
      REAL ZBDTRV(JPLAPF)
      REAL ZRDSKY(JPCHPF)
      DATA ZTAUMN/1.0E-8/
C
C     -----------------------------------------------------------------
C     Cosmic background
      DO 10 J=1,NCHAN
        JF=KCHAN(J)
        ZRDSKY(J)=RDSKY(JF,KSAT)
 10   CONTINUE
C     -----------------------------------------------------------------
C*         6.   CONVERT RADIANCES TO BRIGHTNESS TEMPERATURES.
C               ------- --------- -- ---------- ------------
 600  CONTINUE
      CALL SBRIGVK(PTB,PRD,PTB5,PRD5,KCHAN,JPCHAN,KSAT) ! CLOUDY
C
      CALL SBRIGVK(PTBCL,PRDCL,PTBCL5,PRDCL5,KCHAN,JPCHAN,KSAT) ! CLEAR
C
C     -----------------------------------------------------------------
C*         5.   CALCULATE (PARTLY) CLOUDY RADIANCES.
C               --------- -------- ------ ---------
 500  CONTINUE
      DO 510 J=1,NCHAN
           PRDCL(J)=PRDCL(J)+(1.-PFCLD5(J))*PRD(J)
           PRDO(J)=PRDO(J)+PFCLD5(J)*PRD(J)
           PFCLD(J)=PFCLD(J)+(PRDO5(J)-PRDCL5(J))*PRD(J)
           PRD(J)=0.
 510  CONTINUE
C
C     -----------------------------------------------------------------
C*         4.   CALCULATE OVERCAST RADIANCES.
C               --------- -------- ---------
 400  CONTINUE
C
C*         4.2  INTERPOLATE TO GIVEN CLOUD-TOP PRESSURES.
C
      DO 430 J=1,NCHAN
           IPROF=KPROF(J)
           ICLD=NLVCT5(IPROF)
           ZFRAC5=FRCPT5(IPROF)
           PRDOV(J,ICLD)=PRDOV(J,ICLD)+(1.-ZFRAC5)*PRDO(J)
           PRDOV(J,ICLD-1)=PRDOV(J,ICLD-1)+ZFRAC5*PRDO(J)
           FRCPT(J)=FRCPT(J)+(PRDOV5(J,ICLD-1)-PRDOV5(J,ICLD))*PRDO(J)
           PRDO(J)=0.
 430  CONTINUE
C
C*         4.1  ADD CLOUD EMISSION TO GIVE OVERCAST RADS AT ALL LEVELS.
C               (AND STORE THEM ALL FOR POSSIBLE USE OUTSIDE
C                RTTOV, E.G. IN CLOUD FIRST-GUESS ROUTINE.)
C
CDIR$ IVDEP
      DO 420 J=1,NCHAN
           IPROF=KPROF(J)
           JLEV=NLVCT5(IPROF)
           PBDT(J,JLEV)=PBDT(J,JLEV)+PRDOV(J,JLEV)
           PB(J,JLEV)=PB(J,JLEV)+PTAU5(J,JLEV)*PRDOV(J,JLEV)
           PTAU(J,JLEV)=PTAU(J,JLEV)+PB5(J,JLEV)*PRDOV(J,JLEV)
           PRDOV(J,JLEV)=0.
           JLEV=JLEV-1
           PBDT(J,JLEV)=PBDT(J,JLEV)+PRDOV(J,JLEV)
           PB(J,JLEV)=PB(J,JLEV)+PTAU5(J,JLEV)*PRDOV(J,JLEV)
           PTAU(J,JLEV)=PTAU(J,JLEV)+PB5(J,JLEV)*PRDOV(J,JLEV)
           PRDOV(J,JLEV)=0.
 420  CONTINUE
C               *** THIS ASSUMES BLACK (NON-REFLECTIVE) CLOUD.
C                   NON-BLACK CLOUD COULD BE ADDED AT THIS POINT
C                   QUITE EASILY, INCLUDING REFLECTION OF
C                   DOWNWELLING RADIATION STORED IN BDTR.
C
C     -----------------------------------------------------------------
C*         3.   SURFACE CONTRIBUTION.
C               ------- ------------
 300  CONTINUE
      DO 310 J=1,NCHAN
           PEMS(J)=PEMS(J)+PTAUS5(J)*PBS5(J)*PRDCL(J)
           PTAUS(J)=PTAUS(J)+PEMS5(J)*PBS5(J)*PRDCL(J)
           PBS(J)=PBS(J)+PEMS5(J)*PTAUS5(J)*PRDCL(J)
 310  CONTINUE
C           *** SOLAR REFLECTION BY SURFACE COULD BE ADDED HERE
C
C     -----------------------------------------------------------------
C*         2.   ATMOSPHERIC CONTRIBUTION.
C               ----------- ------------
 200  CONTINUE
C               NEAR-SURFACE LAYER + ADD UPWARD AND DOWNWARD PARTS
CDIR$ IVDEP
      DO 240 J=1,NCHAN
           ILEV1=NLVSF5(KPROF(J))-1
           IF (FRCPS5(KPROF(J)).LT.0.) ILEV1=ILEV1+1
           ZBDT5=0.5*(PBA5(J)+PB5(J,ILEV1))*(PTAU5(J,ILEV1)-PTAUS5(J))
           IF (PTAUS5(J).GT.ZTAUMN) THEN
                ZIC=1./(PTAU5(J,ILEV1)*PTAUS5(J))
                ZBDTR5=PBDTR5(J,ILEV1)+ZBDT5*ZIC
           ELSE
                ZBDTR5=PBDTR5(J,ILEV1)
           ENDIF
           ZBDT=PRDCL(J)
           ZBDTR=PTAUS5(J)**2*(1.-PEMS5(J))*PRDCL(J)
           PTAUS(J)=PTAUS(J)+2.*PTAUS5(J)*ZBDTR5*(1.-PEMS5(J))*PRDCL(J)
           PEMS(J)=PEMS(J)-PTAUS5(J)**2*ZBDTR5*PRDCL(J)
           PRDCL(J)=0.
           PTAUS(J)=PTAUS(J)+(ZBDTR5+ZRDSKY(J))*PRDDN(J)
           ZBDTR=ZBDTR+PRDDN(J)*PTAUS5(J)
           PRDDN(J)=0.
           ZBDT=ZBDT+PRDUP(J)
           PRDUP(J)=0.
           PBDT(J,ILEV1)=PBDT(J,ILEV1)+ZBDT
           PBDTR(J,ILEV1)=PBDTR(J,ILEV1)+ZBDTR
           ZA=0.
           IF (PTAUS5(J).GT.ZTAUMN) THEN
                ZIC=1./(PTAU5(J,ILEV1)*PTAUS5(J))
                ZBDT=ZBDT+ZIC*ZBDTR
                ZA=-ZBDT5*ZIC**2*ZBDTR
           ENDIF
           PTAU(J,ILEV1)=PTAU(J,ILEV1)+PTAUS5(J)*ZA
           PTAUS(J)=PTAUS(J)+PTAU5(J,ILEV1)*ZA
           ZA=0.5*(PTAU5(J,ILEV1)-PTAUS5(J))*ZBDT
           PBA(J)=PBA(J)+ZA
           PB(J,ILEV1)=PB(J,ILEV1)+ZA
           ZA=0.5*(PBA5(J)+PB5(J,ILEV1))*ZBDT
           PTAU(J,ILEV1)=PTAU(J,ILEV1)+ZA
           PTAUS(J)=PTAUS(J)-ZA
 240  CONTINUE
C               LAYERS BETWEEN STANDARD PRESSURE LEVELS
      DO 220 J=1,NCHAN
C          DO 230 JLEV=KLAPF,2,-1
C               JLEV1=JLEV-1
C               ZBDTRV(JLEV)=PBDTR(J,JLEV)
C               PBDTR(J,JLEV)=0.
C               PBDTR(J,JLEV1)=PBDTR(J,JLEV1)+ZBDTRV(JLEV)
C230       CONTINUE
C          DO 232 JLEV=KLAPF,2,-1
C               JLEV1=JLEV-1
C               ZBDT5=0.5*(PB5(J,JLEV)+PB5(J,JLEV1))*
C    *                      (PTAU5(J,JLEV1)-PTAU5(J,JLEV))
C               ZAV(JLEV)=0.
C               ZBDT=0.
C               IF (PTAU5(J,JLEV).GT.ZTAUMN) THEN
C                    ZIC=1./(PTAU5(J,JLEV)*PTAU5(J,JLEV1))
C                    ZBDT=ZBDT+ZBDTRV(JLEV)*ZIC
C                    ZAV(JLEV)=-ZBDT5*ZIC**2*ZBDTRV(JLEV)
C               ENDIF
C               ZBDTV(JLEV)=ZBDT
C               PTAU(J,JLEV)=PTAU(J,JLEV)+PTAU5(J,JLEV1)*ZAV(JLEV)
C232       CONTINUE
C          DO 234 JLEV1=KLAPF-1,1,-1
C               PTAU(J,JLEV1)=PTAU(J,JLEV1)+PTAU5(J,JLEV+1)*ZAV(JLEV+1)
C               PBDT(J,JLEV1)=PBDT(J,JLEV1)+PBDT(J,JLEV+1)
C234       CONTINUE
C          DO 236 JLEV=KLAPF,2,-1
C               JLEV1=JLEV-1
C               ZBDT=ZBDTV(JLEV)+PBDT(J,JLEV)
C               PBDT(J,JLEV)=0.
C               ZAV(JLEV)=0.5*(PTAU5(J,JLEV1)-PTAU5(J,JLEV))*ZBDT
C               PB(J,JLEV)=PB(J,JLEV)+ZAV(JLEV)
C               PB(J,JLEV1)=PB(J,JLEV1)+ZAV(JLEV)
C               ZAV(JLEV)=0.5*(PB5(J,JLEV)+PB5(J,JLEV1))*ZBDT
C               PTAU(J,JLEV)=PTAU(J,JLEV)-ZAV(JLEV)
C               PTAU(J,JLEV1)=PTAU(J,JLEV1)+ZAV(JLEV)
C236       CONTINUE
           DO 232 JLEV=KLAPF,2,-1
                JLEV1=JLEV-1
                ZBDTRV(JLEV)=PBDTR(J,JLEV)
                PBDTR(J,JLEV)=0.
                PBDTR(J,JLEV1)=PBDTR(J,JLEV1)+ZBDTRV(JLEV)
                PBDT(J,JLEV1)=PBDT(J,JLEV1)+PBDT(J,JLEV)
 232       CONTINUE
           DO 234 JLEV=KLAPF,2,-1
                JLEV1=JLEV-1
                ZA=0.
                ZBDT=0.
                ZBDT5=0.5*(PB5(J,JLEV)+PB5(J,JLEV1))*
     *                      (PTAU5(J,JLEV1)-PTAU5(J,JLEV))
                IF (PTAU5(J,JLEV).GT.ZTAUMN) THEN
                     ZIC=1./(PTAU5(J,JLEV)*PTAU5(J,JLEV1))
                     ZBDT=ZBDT+ZBDTRV(JLEV)*ZIC
                     ZA=-ZBDT5*ZIC**2*ZBDTRV(JLEV)
                ENDIF
                PTAU(J,JLEV)=PTAU(J,JLEV)+PTAU5(J,JLEV1)*ZA
                PTAU(J,JLEV1)=PTAU(J,JLEV1)+PTAU5(J,JLEV)*ZA
                ZBDT=ZBDT+PBDT(J,JLEV)
                PBDT(J,JLEV)=0.
                ZA=0.5*(PTAU5(J,JLEV1)-PTAU5(J,JLEV))*ZBDT
                PB(J,JLEV)=PB(J,JLEV)+ZA
                PB(J,JLEV1)=PB(J,JLEV1)+ZA
                ZA=0.5*(PB5(J,JLEV)+PB5(J,JLEV1))*ZBDT
                PTAU(J,JLEV)=PTAU(J,JLEV)-ZA
                PTAU(J,JLEV1)=PTAU(J,JLEV1)+ZA
 234       CONTINUE
 220  CONTINUE
C               LAYER ABOVE TOP PRESSURE LEVEL
      DO 210 J=1,NCHAN
           PBDT(J,1)=PBDT(J,1)+PBDTR(J,1)/PTAU5(J,1)
           PTAU(J,1)=PTAU(J,1)+(PBDTR5(J,1)/PTAU5(J,1))*PBDTR(J,1)
           PBDTR(J,1)=0.
           PB(J,1)=PB(J,1)+(1.-PTAU5(J,1))*PBDT(J,1)
           PTAU(J,1)=PTAU(J,1)-PB5(J,1)*PBDT(J,1)
           PBDT(J,1)=0.
 210  CONTINUE
C
C     -----------------------------------------------------------------
C*         1.   SET UP PLANCK FUNCTIONS, ETC.
C               --- -- ------ ---------  ---
 100  CONTINUE
C
C*         1.3  SET UP CLOUD FRACTIONAL COVERAGE
C               CURRENTLY: SAME FOR ALL IR CHANNELS, 0 FOR MW CHANNELS
C
      DO 130 J=1,NCHAN
           IF (KCHAN(J).LE.JPHIR.OR.KCHAN(J).GT.(JPHIR+JPMSU)) THEN
                CLDF(J)=CLDF(J)+PFCLD(J)
                PFCLD(J)=0.
           ENDIF
 130  CONTINUE
C
C*         1.2  SET UP SURFACE EMISSIVITIES.
C
cc      CALL SEMISSK(KCHAN,KPROF,JPCHAN,PEMS,KSAT)
      DO 120 J=1,NCHAN
        PEMS(J)=0.
 120  CONTINUE
C
C*         1.1  CONVERT ALL TEMPERATURES TO PLANCK FUNCTIONS.
C
      DO 118 J=1,NCHAN
           IPROF=KPROF(J)
           DO 117 JLEV=1,KLAPF
                ZT(J,JLEV)=0.
                ZT5(J,JLEV)=TEMP5(JLEV,IPROF)
 117       CONTINUE
 118  CONTINUE
      DO 116 JLEV=1,KLAPF
           CALL SPLNCXK(PB(1,JLEV),KCHAN,ZT(1,JLEV),
     *                  PB5(1,JLEV),ZT5(1,JLEV),JPCHAN,KSAT)
 116  CONTINUE
      DO 115 JLEV=1,KLAPF
           DO 110 J=1,NCHAN
                TEMP(JLEV,J)=TEMP(JLEV,J)+ZT(J,JLEV)
 110       CONTINUE
 115  CONTINUE
C               SURFACE AIR AND SKIN TEMPERATURES
      DO 107 J=1,NCHAN
           ZT(J,1)=0.
           ZT5(J,1)=TA5(KPROF(J))
 107  CONTINUE
      CALL SPLNCXK(PBA,KCHAN,ZT,PBA5,ZT5,JPCHAN,KSAT)
      DO 105 J=1,NCHAN
           TA(J)=TA(J)+ZT(J,1)
 105  CONTINUE
      DO 103 J=1,NCHAN
           ZT(J,1)=0.
           ZT5(J,1)=TS5(KPROF(J))
 103  CONTINUE
      CALL SPLNCXK(PBS,KCHAN,ZT,PBS5,ZT5,JPCHAN,KSAT)
      DO 101 J=1,NCHAN
           TS(J)=TS(J)+ZT(J,1)
 101  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END
