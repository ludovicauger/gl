      SUBROUTINE RTINT(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT,
     *EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL)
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
C          *CALL* *RTINT(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT,*
C    *EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL)*
C                KNPF   -  NUMBER OF PROFILES USED
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS)
C               *PRAD*  -  OUTPUT ARRAY OF RADIANCES
C               *PTB*  -   OUTPUT ARRAY OF BRIGHTNESS TEMPERATURES
C               *KSAT* -   INPUT SATELLITE INDEX
C               *EMS*  -   SURFACE EMISSIVITIES (CHANS*PROFS)
C               *TAU*  -   TRANSMITTANCES FROM EACH LEVEL TO SPACE
C                          (CHANS*PROFS, STD PRESS LEVELS)
C               *TAUSFC* - TRANSMITTANCES FROM SURFACE TO SPACE
C               *B*    -   PLANCK FUNCTIONS FOR TEMPERATURES PROFILES
C                          (CHANS*PROFS, STD PRESS LEVELS)
C               *BA*   -   PLANCK FUNTIONS FOR SURFACE AIR TEMPERATURES
C               *BS*   -   PLANCK FUNTIONS FOR SURFACE SKIN TEMPERATURES
C               *RADOV* -  OVERCAST RADIANCES FOR CLOUD AT EACH STD P LEVEL
C               *RADO* -   OVERCAST RADIANCES FOR GIVEN CLOUD-TOP PRESSURES
C               *BDT*  -   STORES UPWELLING RADIATION FROM ATMOSPHERE H
C                          ABOVE EACH LEVEL.
C               *BDTR* -   STORES DOWNWELLING RADIATION AT EACH LEVEL FROM
C                          ATMOSPHERE ABOVE
C               *FCLD* -   EFFECTIVE FRACTIONAL CLOUD COVER (CHANS*PROFS)F
C               *RADCL* -  CLEAR COLUMN RADIANCES
C               *TBCL* -   CLEAR COLUMN BRIGHTNESS TEMPERATURES IN K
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
#include "ircld.h"
#include "prfvar.h"
#include "rtstor.h"
#include "trans.h"
#include "surf.h"
C
      INTEGER, INTENT(IN) :: KNPF, KNCHPF
      REAL PRAD(KNCHPF),PTB(KNCHPF),EMS(KNCHPF)
      REAL ZT(KNCHPF)
      INTEGER KCHAN(KNCHPF),KPROF(KNCHPF)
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
 105       CONTINUE
           CALL PLNCX(B(1:KNCHPF,JLEV),KCHAN,ZT,KNCHPF,KSAT)
 110  CONTINUE
C               SURFACE AIR AND SKIN TEMPERATURES
      DO 115 J=1,KNCHPF
           ZT(J)=TA(KPROF(J))
 115  CONTINUE
      CALL PLNCX(BA,KCHAN,ZT,KNCHPF,KSAT)
      DO 117 J=1,KNCHPF
           ZT(J)=TS(KPROF(J))
 117  CONTINUE
      CALL PLNCX(BS,KCHAN,ZT,KNCHPF,KSAT)
C
C*         1.2  SET UP SURFACE EMISSIVITIES.
C
      CALL EMISS(KNCHPF,KCHAN,KPROF,EMS,KSAT)
C
C*         1.3  SET UP CLOUD FRACTIONAL COVERAGE
C            CURRENTLY: SAME FOR ALL HIRS CHANNELS, 0 FOR MW CHANNELS
C
      DO 130 J=1,KNCHPF
           IF (KCHAN(J).LE.JPHIR)THEN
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
           BDT(J,1)=B(J,1)*(1.-TAU(J,1))      ! UPWARD
           BDTR(J,1)=BDT(J,1)/TAU(J,1)        ! DOWNWARD
 210  CONTINUE
C               LAYERS BETWEEN STANDARD PRESSURE LEVELS
      DO 230 JLEV=2,JPLEV
           JLEV1=JLEV-1
           DO 220 J=1,KNCHPF
                ZBDT=0.5*(B(J,JLEV)+B(J,JLEV1))*
     *                      (TAU(J,JLEV1)-TAU(J,JLEV))
                BDT(J,JLEV)=BDT(J,JLEV1)+ZBDT
                IF (TAU(J,JLEV).GT.ZTAUMN) THEN
                     ZBDTR=BDTR(J,JLEV1)+
     *                      ZBDT/(TAU(J,JLEV)*TAU(J,JLEV1))
                ELSE
                     ZBDTR=BDTR(J,JLEV1)
                ENDIF
                BDTR(J,JLEV)=ZBDTR
 220       CONTINUE
 230  CONTINUE
C               NEAR-SURFACE LAYER + ADD UPWARD AND DOWNWARD PARTS
      DO 240 J=1,KNCHPF
           ILEV1=NLEVSF(KPROF(J))-1
           IF (FRACPS(KPROF(J)).LT.0.) ILEV1=ILEV1+1
           ZBDT=0.5*(BA(J)+B(J,ILEV1))*(TAU(J,ILEV1)-TAUSFC(J))
           IF (TAUSFC(J).GT.ZTAUMN) THEN
                ZBDTR=BDTR(J,ILEV1)+ZBDT/(TAU(J,ILEV1)*TAUSFC(J))
           ELSE
                ZBDTR=BDTR(J,ILEV1)
           ENDIF
           ZBDT=BDT(J,ILEV1)+ZBDT
           RADCL(J)=ZBDT+ZBDTR*(1.-EMS(J))*TAUSFC(J)*TAUSFC(J)
 240  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   SURFACE CONTRIBUTION.
C               ------- ------------
 300  CONTINUE
      DO 310 J=1,KNCHPF
           RADCL(J)=RADCL(J)+EMS(J)*TAUSFC(J)*BS(J)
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
                RADOV(J,JLEV)=BDT(J,JLEV)+B(J,JLEV)*TAU(J,JLEV)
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
           ICLD=NLEVCD(IPROF)
           ZFRAC=FRACPC(IPROF)
           RADO(J)=RADOV(J,ICLD)*(1.-ZFRAC)+RADOV(J,ICLD-1)*ZFRAC
 430  CONTINUE
C
C     -----------------------------------------------------------------
C*         5.   CALCULATE (PARTLY) CLOUDY RADIANCES.
C               --------- -------- ------ ---------
 500  CONTINUE
      DO 510 J=1,KNCHPF
           PRAD(J)=RADCL(J)*(1.-FCLD(J))+RADO(J)*FCLD(J)
 510  CONTINUE
C
C     -----------------------------------------------------------------
C*         6.   CONVERT RADIANCES TO BRIGHTNESS TEMPERATURES.
C               ------- --------- -- ---------- ------------
 600  CONTINUE
      CALL BRIGV(PTB,PRAD,KCHAN,KNCHPF,KSAT)       !    CLOUDY
      CALL BRIGV(TBCL,RADCL,KCHAN,KNCHPF,KSAT)     !    CLEAR
C
C     -----------------------------------------------------------------
C
      RETURN
      END



