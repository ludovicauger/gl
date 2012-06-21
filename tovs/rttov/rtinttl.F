      SUBROUTINE RTINTTL(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,PRAD5,PTB5,
     *KSAT,EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL,
     *EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *RADCL5,TBCL5,
     *SNAD2,CNAD2,CZEN,CZEN2,SZEN2,
     *FRCPC5,NLEVC5,FRACPC,
     *TEMP,WMIX,OZON,TA,TS,CLDF,EMIS,EMIS1,TEMP5,TA5,TS5,
     *NLEVS5,FRCPS5,NSTYP5,SURFW5,FRACPS,SURFW)
C
C**** *RTINTTL* - TL OF INTEGRATION OF *RT* EQUATION IN RTTOV.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE TO
C          TO PERFORM INTEGRATION OF RADIATIVE TRANSFER EQUATION
C          IN RTTOV SUITE, CALCULATING RADIANCES AND BRIGHTNESS
C          TEMPERATURES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTINTTL(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,PRAD5,PTB5,*
C    *KSAT,EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL,*
C    *EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,*
C    *RADCL5,TBCL5)*
C               *KNPF*  -  NUMBER OF PROFILES USED
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS)
C               *PRAD*  -  OUTPUT ARRAY OF TL RADIANCES
C               *PTB*  -   OUTPUT ARRAY OF TL BRIGHTNESS TEMPERATURES
C               *PRAD5* -  INPUT ARRAY OF RADIANCES
C               *PTB5* -   INPUT ARRAY OF BRIGHTNESS TEMPERATURES
C               *KSAT* -   INPUT SATELLITE INDEX
C               *EMS*  -   TL OF EMS5
C               *TAU*  -   TL OF TAU5
C               *TAUSFC* - TL OF TAUSF5
C               *B*    -   TL OF B5
C               *BA*   -   TL OF BA5
C               *BS*   -   TL OF BS5
C               *RADOV* -  TL OF RADOV5
C               *RADO* -   TL OF RADO5
C               *BDT*  -   TL OF BDT5
C               *BDTR* -   TL OF BDTR5
C               *FCLD* -   TL OF FCLD5
C               *RADCL* -  TL OF RADCL5
C               *TBCL* -   TL OF TBCL5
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
C          * /PRFVARTL/, IRCLDTL/.*
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          PLNCXTL:  CALCULATES TL OF PLANCK FUNCS FOR ARRAY OF TEMPS
C          EMISSTL:  TL OF SET-UP OF EMISS ARRAY FOR ALL CHANS*PROFS
C          BRIGVTL:  TL OF CONVERSION OF RADS TO BR. TEMPS FOR AN ARRAY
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
C          13/8/92.  FOR VERSION 2.  MOVE BIG ARRAYS OUT OF COMMON.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "rtstortl.h"
#include "transtl.h"
C
      INTEGER, INTENT(IN) :: KNPF, KNCHPF
      REAL PRAD(KNCHPF),PTB(KNCHPF),PRAD5(KNCHPF),PTB5(KNCHPF)
      REAL EMS(KNCHPF),EMS5(KNCHPF)
      REAL SNAD2(JPPF),CNAD2(JPPF),CZEN(JPPF),CZEN2(JPPF)
      REAL SZEN2(JPPF)
      REAL FRCPC5(JPPF)
      INTEGER NLEVC5(JPPF)
      REAL FRACPC(JPPF)
      REAL ZT(KNCHPF),ZT5(KNCHPF)
      INTEGER KCHAN(KNCHPF),KPROF(KNCHPF)
      REAL TEMP(JPLEV,JPPF),WMIX(JPLEV,JPPF),OZON(JPLEV,JPPF),
     *TA(JPPF),TS(JPPF),CLDF(JPPF),EMIS(JPCHPF),EMIS1(JPCHPF)
      REAL TEMP5(JPLEV,JPPF),TA5(JPPF),TS5(JPPF)
      REAL FRCPS5(JPPF),SURFW5(JPPF)
      INTEGER NLEVS5(JPPF),NSTYP5(JPPF)
C
      REAL FRACPS(JPPF),SURFW(JPPF)
      DATA ZTAUMN/1.0E-8/
C
C     -----------------------------------------------------------------
C*         1.   SET UP PLANCK FUNCTIONS, ETC.
C               --- -- ------ ---------  ---
 100  CONTINUE
C
C*         1.1  CONVERT ALL TEMPERATURES TO PLANCK FUNCTIONS.
C
      DO 110 JLEV=1,JPLEV
           DO 105 J=1,KNCHPF
                ZT(J)=TEMP(JLEV,KPROF(J))
                ZT5(J)=TEMP5(JLEV,KPROF(J))
 105       CONTINUE
           CALL PLNCXTL(B(1:KNCHPF,JLEV),KCHAN,ZT,
     *                  B5(1:KNCHPF,JLEV),ZT5,KNCHPF,KSAT)
 110  CONTINUE
C               SURFACE AIR AND SKIN TEMPERATURES
      DO 115 J=1,KNCHPF
           ZT(J)=TA(KPROF(J))
           ZT5(J)=TA5(KPROF(J))
 115  CONTINUE
      CALL PLNCXTL(BA,KCHAN,ZT,BA5,ZT5,KNCHPF,KSAT)
      DO 117 J=1,KNCHPF
           ZT(J)=TS(KPROF(J))
           ZT5(J)=TS5(KPROF(J))
 117  CONTINUE
      CALL PLNCXTL(BS,KCHAN,ZT,BS5,ZT5,KNCHPF,KSAT)
C
C*         1.2  SET UP SURFACE EMISSIVITIES.
C
      CALL EMISSTL(KNCHPF,KCHAN,KPROF,EMS,KSAT,
     *SNAD2,CNAD2,CZEN,CZEN2,SZEN2,
     *TS,EMIS,EMIS1,TS5,
     *NSTYP5,SURFW5,SURFW)
C
C*         1.3  SET UP CLOUD FRACTIONAL COVERAGE
C               CURRENTLY: SAME FOR ALL IR CHANNELS, 0 FOR MW CHANNELS
C
      DO 130 J=1,KNCHPF
           IF (KCHAN(J).LE.JPHIR) THEN
                FCLD(J)=CLDF(KPROF(J))
           ELSE
                FCLD(J)=0.
           ENDIF
 130  CONTINUE
C
C     -----------------------------------------------------------------
C*         2.   ATMOSPHERIC CONTRIBUTION.
C               ----------- ------------
 200  CONTINUE
C               LAYER ABOVE TOP PRESSURE LEVEL
      DO 210 J=1,KNCHPF
           BDT(J,1)=B(J,1)*(1.-TAU5(J,1))-B5(J,1)*TAU(J,1)    ! UPWARD
           BDTR(J,1)=(BDT(J,1)-BDTR5(J,1)*TAU(J,1))/TAU5(J,1) ! DOWNWARD
 210  CONTINUE
C               LAYERS BETWEEN STANDARD PRESSURE LEVELS
      DO 230 JLEV=2,JPLEV
           JLEV1=JLEV-1
           DO 220 J=1,KNCHPF
                ZBDT5=0.5*(B5(J,JLEV)+B5(J,JLEV1))*
     *                      (TAU5(J,JLEV1)-TAU5(J,JLEV))
                ZBDT=0.5*((B(J,JLEV)+B(J,JLEV1))*
     *                      (TAU5(J,JLEV1)-TAU5(J,JLEV))
     *                   +(B5(J,JLEV)+B5(J,JLEV1))*
     *                      (TAU(J,JLEV1)-TAU(J,JLEV)))
                BDT(J,JLEV)=BDT(J,JLEV1)+ZBDT
                IF (TAU5(J,JLEV).GT.ZTAUMN) THEN
                     ZIC=1./(TAU5(J,JLEV)*TAU5(J,JLEV1))
                     ZBDTR=BDTR(J,JLEV1) + (ZBDT-(ZBDT5*ZIC)*
     *                     (TAU(J,JLEV)*TAU5(J,JLEV1)+
     *                      TAU5(J,JLEV)*TAU(J,JLEV1)))*ZIC
                ELSE
                     ZBDTR=BDTR(J,JLEV1)
                ENDIF
                BDTR(J,JLEV)=ZBDTR
 220       CONTINUE
 230  CONTINUE
C               NEAR-SURFACE LAYER + ADD UPWARD AND DOWNWARD PARTS
      DO 240 J=1,KNCHPF
           ILEV1=NLEVS5(KPROF(J))-1
           IF (FRCPS5(KPROF(J)).LT.0.) ILEV1=ILEV1+1
           ZBDT5=0.5*(BA5(J)+B5(J,ILEV1))*(TAU5(J,ILEV1)-TAUSF5(J))
           ZBDT=0.5*((BA(J)+B(J,ILEV1))*(TAU5(J,ILEV1)-TAUSF5(J))
     *             +(BA5(J)+B5(J,ILEV1))*(TAU(J,ILEV1)-TAUSFC(J)))
           IF (TAUSF5(J).GT.ZTAUMN) THEN
                ZIC=1./(TAU5(J,ILEV1)*TAUSF5(J))
                ZBDTR5=BDTR5(J,ILEV1)+ZBDT5*ZIC
                ZBDTR=BDTR(J,ILEV1) + (ZBDT-(ZBDT5*ZIC)*(TAU(J,ILEV1)
     *                *TAUSF5(J)+TAU5(J,ILEV1)*TAUSFC(J)))*ZIC
           ELSE
                ZBDTR5=BDTR5(J,ILEV1)
                ZBDTR=BDTR(J,ILEV1)
           ENDIF
           ZBDT=BDT(J,ILEV1)+ZBDT
           RADCL(J)=ZBDT + TAUSF5(J)*((1.-EMS5(J))*(TAUSF5(J)*ZBDTR
     *               +2.*TAUSFC(J)*ZBDTR5) - EMS(J)*TAUSF5(J)*ZBDTR5)
 240  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   SURFACE CONTRIBUTION.
C               ------- ------------
 300  CONTINUE
      DO 310 J=1,KNCHPF
           RADCL(J)=RADCL(J) + (EMS(J)*TAUSF5(J)+EMS5(J)*TAUSFC(J))
     *               *BS5(J) + EMS5(J)*TAUSF5(J)*BS(J)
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
      DO 410 JLEV=1,JPLEV
           DO 420 J=1,KNCHPF
                RADOV(J,JLEV)=BDT(J,JLEV) + B(J,JLEV)*TAU5(J,JLEV)
     *                        + B5(J,JLEV)*TAU(J,JLEV)
 420       CONTINUE
 410  CONTINUE
C               *** THIS ASSUMES BLACK (NON-REFLECTIVE) CLOUD.
C                   NON-BLACK CLOUD COULD BE ADDED AT THIS POINT
C                   QUITE EASILY, INCLUDING REFLECTION OF
C                   DOWNWELLING RADIATION STORED IN BDTR.
C
C*         4.2  INTERPOLATE TO GIVEN CLOUD-TOP PRESSURES.
C
      DO 430 J=1,KNCHPF
           IPROF=KPROF(J)
           ICLD=NLEVC5(IPROF)
           ZFRAC5=FRCPC5(IPROF)
           RADO(J)=RADOV(J,ICLD)*(1.-ZFRAC5) + RADOV(J,ICLD-1)*ZFRAC5
     *             + (RADOV5(J,ICLD-1)-RADOV5(J,ICLD))*FRACPC(IPROF)
 430  CONTINUE
C
C     -----------------------------------------------------------------
C*         5.   CALCULATE (PARTLY) CLOUDY RADIANCES.
C               --------- -------- ------ ---------
 500  CONTINUE
      DO 510 J=1,KNCHPF
           PRAD(J)=RADCL(J)*(1.-FCLD5(J)) + RADO(J)*FCLD5(J)
     *             + (RADO5(J)-RADCL5(J))*FCLD(J)
 510  CONTINUE
C
C     -----------------------------------------------------------------
C*         6.   CONVERT RADIANCES TO BRIGHTNESS TEMPERATURES.
C               ------- --------- -- ---------- ------------
 600  CONTINUE
      CALL BRIGVTL(PTB,PRAD,PTB5,PRAD5,KCHAN,KNCHPF,KSAT)     ! CLOUDY
      CALL BRIGVTL(TBCL,RADCL,TBCL5,RADCL5,KCHAN,KNCHPF,KSAT) ! CLEAR
C
C     -----------------------------------------------------------------
C
      RETURN
      END



