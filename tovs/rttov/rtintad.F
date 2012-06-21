      SUBROUTINE RTINTAD(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,PRAD5,PTB5,
     *KINRAD,KSAT,EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,
     *TBCL,EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *RADCL5,TBCL5)
C
C**** *RTINTAD* - AD OF INTEGRATION OF *RT* EQUATION IN RTTOV.
C
C     PURPOSE.
C     --------
C          AD OF ROUTINE TO
C          TO PERFORM INTEGRATION OF RADIATIVE TRANSFER EQUATION
C          IN RTTOV SUITE, CALCULATING RADIANCES AND BRIGHTNESS
C          TEMPERATURES.
C
C**   INTERFACE.
C     ----------
C        *CALL* *RTINTAD(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,PRAD5,PTB5,KINRAD,*
C    *KSAT,EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL,*
C    *EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,*
C    *RADCL5,TBCL5)*
C               *KNPF*  -  NUMBER OF PROFILES USED
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS)
C               *PRAD*  -  INPUT ARRAY OF AD RADIANCES
C               *PTB*  -   INPUT ARRAY OF AD BRIGHTNESS TEMPERATURES
C               *PRAD5* -  INPUT ARRAY OF RADIANCES
C               *PTB5* -   INPUT ARRAY OF BRIGHTNESS TEMPERATURES
C               *KINRAD* - INPUT SWITCH: 1=RADS 2=BR.TEMPS
C               *KSAT* -   INPUT SATELLITE INDEX
C               *EMS*  -   AD OF EMS5
C               *TAU*  -   AD OF TAU5
C               *TAUSFC* - AD OF TAUSF5
C               *B*    -   AD OF B5
C               *BA*   -   AD OF BA5
C               *BS*   -   AD OF BS5
C               *RADOV* -  AD OF RADOV5
C               *RADO* -   AD OF RADO5
C               *BDT*  -   AD OF BDT5
C               *BDTR* -   AD OF BDTR5
C               *FCLD* -   AD OF FCLD5
C               *RADCL* -  AD OF RADCL5
C               *TBCL* -   AD OF TBCL5
C               *EMS5* -   SURFACE EMISSIVITIES (CHANS*PROFS)
C               *TAU5* -   TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANS*PROFS, STD PRESS LEVELS)
C               *TAUSF5* - TRANSMITTANCES FROM SURFACE TO SPACE
C               *B5*   -   PLANCK FUNCTIONS FOR TEMPERATURES PROFILES
C                          (CHANS*PROFS, STD PRESS LEVELS)
C               *BA5*  -   PLANCK FUNTIONS FOR SURFACE AIR TEMPERATURES
C               *BS5*  -   PLANCK FUNTIONS FOR SURFACE SKIN TEMPERATURES
C               *RADOV5* - OVERCAST RADIANCES FOR CLOUD AT EACH STD P LEVEL
C               *RADO5* -  OVERCAST RADIANCES FOR GIVEN CLOUD-TOP PRESSURES
C               *BDT5* -   STORES UPWELLING RADIATION FROM ATMOSPHERE H
C                          ABOVE EACH LEVEL.
C               *BDTR5* -  STORES DOWNWELLING RADIATION AT EACH LEVEL FROM
C                          ATMOSPHERE ABOVE
C               *FCLD5* -  EFFECTIVE FRACTIONAL CLOUD COVER (CHANS*PROFS)F
C               *RADCL5* - CLEAR COLUMN RADIANCES
C               *TBCL5* -  CLEAR COLUMN BRIGHTNESS TEMPERATURES IN K
C          INPUT ALSO FROM *COMMON*S * /PRFVAR/, /IRCLD/,*
C          OUTPUT TO *COMMON*S * /PRFVARTL/, /IRCLDTL/,*
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          PLNCXAD:  CALCULATES AD OF PLANCK FUNCS FOR ARRAY OF TEMPS
C          EMISSAD:  AD OF SET-UP OF EMISS ARRAY FOR ALL CHANS*PROFS
C          BRIGVAD:  AD OF CONVERSION OF RADS TO BR. TEMPS FOR AN ARRAY
C                    OF CHANNELS*PROFILES.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        25/06/91.
C
C     MODIFICATIONS.
C     --------------
C          04/09/92. FOR VERSION 2.  MOVE BIG ARRAYS OUT OF COMMON.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "ircldtl.h"
#include "prfvartl.h"
#include "rtstortl.h"
#include "transtl.h"
#include "surftl.h"
C
      INTEGER, INTENT(IN) :: KNPF, KNCHPF
      REAL PRAD(KNCHPF),PTB(KNCHPF),PRAD5(KNCHPF),PTB5(KNCHPF)
      REAL EMS(KNCHPF),EMS5(KNCHPF)
      REAL ZFRCPC(KNCHPF),ZT(KNCHPF,NJPLEV),ZT5(KNCHPF,NJPLEV)
      INTEGER KCHAN(KNCHPF),KPROF(KNCHPF)
      DATA ZTAUMN/1.0E-8/
C
C     -----------------------------------------------------------------
C*         6.   CONVERT RADIANCES TO BRIGHTNESS TEMPERATURES.
C               ------- --------- -- ---------- ------------
 600  CONTINUE
      IF (KINRAD.EQ.2) THEN
           CALL BRIGVAD(PTB,PRAD,PTB5,PRAD5,KCHAN,KNCHPF,KSAT) ! CLOUDY
      ENDIF
C
C          NOTE: CLEAR VALUES ARE NOT AN INPUT
C     CALL BRIGVTL(TBCL,RADCL,TBCL5,RADCL5,KCHAN,KNCHPF,KSAT)
C
C     -----------------------------------------------------------------
C*         5.   CALCULATE (PARTLY) CLOUDY RADIANCES.
C               --------- -------- ------ ---------
 500  CONTINUE
      DO 510 J=1,KNCHPF
           RADCL(J)=(1.-FCLD5(J))*PRAD(J)
           RADO(J)=FCLD5(J)*PRAD(J)
           FCLD(J)=(RADO5(J)-RADCL5(J))*PRAD(J)
 510  CONTINUE
C
C     -----------------------------------------------------------------
C*         4.   CALCULATE OVERCAST RADIANCES.
C               --------- -------- ---------
 400  CONTINUE
C
C*         4.2  INTERPOLATE TO GIVEN CLOUD-TOP PRESSURES.
C
      DO 430 J=1,KNCHPF
           IPROF=KPROF(J)
           ICLD=NLEVC5(IPROF)
           ZFRAC5=FRCPC5(IPROF)
           RADOV(J,ICLD)=(1.-ZFRAC5)*RADO(J)
           RADOV(J,ICLD-1)=ZFRAC5*RADO(J)
           ZFRCPC(J)=(RADOV5(J,ICLD-1)-RADOV5(J,ICLD))*RADO(J)
 430  CONTINUE
      DO 428 J=1,KNCHPF
           IPROF=KPROF(J)
           FRACPC(IPROF)=FRACPC(IPROF)+ZFRCPC(J)
 428  CONTINUE
C
C*         4.1  ADD CLOUD EMISSION TO GIVE OVERCAST RADS AT ALL LEVELS.
C               (AND STORE THEM ALL FOR POSSIBLE USE OUTSIDE
C                RTTOV, E.G. IN CLOUD FIRST-GUESS ROUTINE.)
C
      DO 420 J=1,KNCHPF
           IPROF=KPROF(J)
           JLEV=NLEVC5(IPROF)
           BDT(J,JLEV)=RADOV(J,JLEV)
           B(J,JLEV)=TAU5(J,JLEV)*RADOV(J,JLEV)
           TAU(J,JLEV)=B5(J,JLEV)*RADOV(J,JLEV)
           JLEV=JLEV-1
           BDT(J,JLEV)=RADOV(J,JLEV)
           B(J,JLEV)=TAU5(J,JLEV)*RADOV(J,JLEV)
           TAU(J,JLEV)=B5(J,JLEV)*RADOV(J,JLEV)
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
      DO 310 J=1,KNCHPF
           EMS(J)=TAUSF5(J)*BS5(J)*RADCL(J)
           TAUSFC(J)=EMS5(J)*BS5(J)*RADCL(J)
           BS(J)=EMS5(J)*TAUSF5(J)*RADCL(J)
 310  CONTINUE
C           *** SOLAR REFLECTION BY SURFACE COULD BE ADDED HERE
C
C     -----------------------------------------------------------------
C*         2.   ATMOSPHERIC CONTRIBUTION.
C               ----------- ------------
 200  CONTINUE
C               NEAR-SURFACE LAYER + ADD UPWARD AND DOWNWARD PARTS
CDIR$ IVDEP
      DO 240 J=1,KNCHPF
           ILEV1=NLEVS5(KPROF(J))-1
           IF (FRCPS5(KPROF(J)).LT.0.) ILEV1=ILEV1+1
           ZBDT5=0.5*(BA5(J)+B5(J,ILEV1))*(TAU5(J,ILEV1)-TAUSF5(J))
           IF (TAUSF5(J).GT.ZTAUMN) THEN
                ZIC=1./(TAU5(J,ILEV1)*TAUSF5(J))
                ZBDTR5=BDTR5(J,ILEV1)+ZBDT5*ZIC
           ELSE
                ZBDTR5=BDTR5(J,ILEV1)
           ENDIF
           ZBDT=RADCL(J)
           ZBDTR=TAUSF5(J)**2*(1.-EMS5(J))*RADCL(J)
           TAUSFC(J)=TAUSFC(J)+2.*TAUSF5(J)*ZBDTR5*(1.-EMS5(J))*RADCL(J)
           EMS(J)=EMS(J)-TAUSF5(J)**2*ZBDTR5*RADCL(J)
           BDT(J,ILEV1)=BDT(J,ILEV1)+ZBDT
           BDTR(J,ILEV1)=ZBDTR
           ZA=0.
           IF (TAUSF5(J).GT.ZTAUMN) THEN
                ZIC=1./(TAU5(J,ILEV1)*TAUSF5(J))
                ZBDT=ZBDT+ZIC*ZBDTR
                ZA=-ZBDT5*ZIC**2*ZBDTR
           ENDIF
           TAU(J,ILEV1)=TAU(J,ILEV1)+TAUSF5(J)*ZA
           TAUSFC(J)=TAUSFC(J)+TAU5(J,ILEV1)*ZA
           ZA=0.5*(TAU5(J,ILEV1)-TAUSF5(J))*ZBDT
           BA(J)=ZA
           B(J,ILEV1)=B(J,ILEV1)+ZA
           ZA=0.5*(BA5(J)+B5(J,ILEV1))*ZBDT
           TAU(J,ILEV1)=TAU(J,ILEV1)+ZA
           TAUSFC(J)=TAUSFC(J)-ZA
 240  CONTINUE
C               LAYERS BETWEEN STANDARD PRESSURE LEVELS
      DO 230 JLEV=JPLEV,2,-1
           JLEV1=JLEV-1
           DO 220 J=1,KNCHPF
                ZBDT5=0.5*(B5(J,JLEV)+B5(J,JLEV1))*
     *                      (TAU5(J,JLEV1)-TAU5(J,JLEV))
                ZBDT=0.
                ZBDTR=BDTR(J,JLEV)
                BDTR(J,JLEV1)=BDTR(J,JLEV1)+ZBDTR
                ZA=0.
                IF (TAU5(J,JLEV).GT.ZTAUMN) THEN
                     ZIC=1./(TAU5(J,JLEV)*TAU5(J,JLEV1))
                     ZBDT=ZBDT+ZBDTR*ZIC
                     ZA=-ZBDT5*ZIC**2*ZBDTR
                ENDIF
                TAU(J,JLEV)=TAU(J,JLEV)+TAU5(J,JLEV1)*ZA
                TAU(J,JLEV1)=TAU(J,JLEV1)+TAU5(J,JLEV)*ZA
                BDT(J,JLEV1)=BDT(J,JLEV1)+BDT(J,JLEV)
                ZBDT=ZBDT+BDT(J,JLEV)
                ZA=0.5*(TAU5(J,JLEV1)-TAU5(J,JLEV))*ZBDT
                B(J,JLEV)=B(J,JLEV)+ZA
                B(J,JLEV1)=B(J,JLEV1)+ZA
                ZA=0.5*(B5(J,JLEV)+B5(J,JLEV1))*ZBDT
                TAU(J,JLEV)=TAU(J,JLEV)-ZA
                TAU(J,JLEV1)=TAU(J,JLEV1)+ZA
 220       CONTINUE
 230  CONTINUE
C               LAYER ABOVE TOP PRESSURE LEVEL
      DO 210 J=1,KNCHPF
           BDT(J,1)=BDT(J,1)+BDTR(J,1)/TAU5(J,1)
           TAU(J,1)=TAU(J,1)+(BDTR5(J,1)/TAU5(J,1))*BDTR(J,1)
           B(J,1)=B(J,1)+(1.-TAU5(J,1))*BDT(J,1)
           TAU(J,1)=TAU(J,1)-B5(J,1)*BDT(J,1)
 210  CONTINUE
C
C     -----------------------------------------------------------------
C*         1.   SET UP PLANCK FUNCTIONS, ETC.
C               --- -- ------ ---------  ---
 100  CONTINUE
C
C*         1.3  SET UP CLOUD FRACTIONAL COVERAGE
C               CURRENTLY: SAME FOR ALL HIRS CHANNELS, 0 FOR MW CHANNELS
C
      DO 130 J=1,KNCHPF
           IF (KCHAN(J).LE.JPHIR) THEN
                JJ=KPROF(J)
                CLDF(JJ)=CLDF(JJ)+FCLD(J)
           ENDIF
 130  CONTINUE
C
C*         1.2  SET UP SURFACE EMISSIVITIES.
C
      CALL EMISSAD(KNCHPF,KCHAN,KPROF,EMS,KSAT)
C
C*         1.1  CONVERT ALL TEMPERATURES TO PLANCK FUNCTIONS.
C
      DO 118 J=1,KNCHPF
           IPROF=KPROF(J)
           DO 117 JLEV=1,JPLEV
                ZT(J,JLEV)=0.
                ZT5(J,JLEV)=TEMP5(JLEV,IPROF)
 117       CONTINUE
 118  CONTINUE
      DO 116 JLEV=1,JPLEV
           CALL PLNCXAD(B(1:KNCHPF,JLEV),KCHAN,ZT(1:KNCHPF,JLEV),
     *             B5(1:KNCHPF,JLEV),ZT5(1:KNCHPF,JLEV),KNCHPF,KSAT)
 116  CONTINUE
      DO 110 J=1,KNCHPF
           IPROF=KPROF(J)
           DO 115 JLEV=1,JPLEV
                TEMP(JLEV,IPROF)=TEMP(JLEV,IPROF)+ZT(J,JLEV)
 115       CONTINUE
 110  CONTINUE
C               SURFACE AIR AND SKIN TEMPERATURES
      DO 107 J=1,KNCHPF
           ZT(J,1)=0.
           ZT5(J,1)=TA5(KPROF(J))
 107  CONTINUE
      CALL PLNCXAD(BA,KCHAN,ZT,BA5,ZT5,KNCHPF,KSAT)
      DO 105 J=1,KNCHPF
           IPROF=KPROF(J)
           TA(IPROF)=TA(IPROF)+ZT(J,1)
 105  CONTINUE
      DO 103 J=1,KNCHPF
           ZT(J,1)=0.
           ZT5(J,1)=TS5(KPROF(J))
 103  CONTINUE
      CALL PLNCXAD(BS,KCHAN,ZT,BS5,ZT5,KNCHPF,KSAT)
      DO 101 J=1,KNCHPF
           IPROF=KPROF(J)
           TS(IPROF)=TS(IPROF)+ZT(J,1)
 101  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



