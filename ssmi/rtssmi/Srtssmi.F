      SUBROUTINE SRTSSMI(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,
     *                  PPRES,PANGL,PAZIS,PANGS,PANGA,KCLD,KSURF,
     *                  KSAT,JPCHAN,KCHAN,KPROF,
     *                  PAV,PSAV,PSSV,PCV,
     *                  PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,
     *                  PTAU,PTAUS,
     *                  PEMSEA,PRDUP,PRDDN,PRDSC)
C
C**** *RTSSMI* - FAST *RT* MODEL FOR SSM/I.
C
C     PURPOSE.
C     --------
C          TO COMPUTE MULTI-CHANNEL ATOVS RADIANCES AND BRIGHTNESS
C          TEMPERATURES FOR MANY PROFILES.
C
C**   INTERFACE.
C     ----------
C    *CALL*     *RTSSMI(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,   *
C    *                  PPRES,PANGL,PANGS,PANGA,KCLD,KSURF, *
C    *                  KSAT,JPCHAN,KCHAN,KPROF,            *
C    *                  PAV,PSAV,PSSV,PCV,                  *
C    *                  PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,     *
C    *                  PTAU,PTAUS)                         *
C          INPUT CONSTANTS:
C               *KNPF*  -  NUMBER OF PROFILE VECTORS
C               *KLAPF*  - LENGTH OF EACH PROFILE VECTOR
C               *KNAV*   - NUMBER OF ATMOSPHERIC PROFILE VARIABLES
C                    CURRENTLY 4:   TEMPERATURE (K)
C                                   SPECIFIC HUMIDITY (KG/KG)
C                                   OZONE MIXING RATIO (KG/KG)
C                                   CLOUD LIQUID WATER (KG/KG) 
C                    [LATER: ICE WATER, PRECIP, AEROSOL, .. ?]
C               *KNSAV*  - INPUT NUMBER OF SURFACE AIR VARIABLES
C                    CURRENTLY 7:   PRESSURE (HPA)
C                                   WIND SPEED (10M-NEUTRAL) (M/S)
C                                   WIND DIRECTION/NORTH (0:2PI) (RAD)
C                                   TEMPERATURE (K)
C                                   SPECIFIC HUMIDITY (KG/KG)
C                                   OZONE MIXING RATIO (KG/KG)
C                                   CLOUD LIQUID WATER (KG/KG) 
C               *KNSSV*  - INPUT NUMBER OF SURFACE SKIN VARIABLES
C                    CURRENTLY 5:   TEMPERATURE (K)
C                                   4 * MW SURFACE EMISS PARAMS (GRODY MODEL)
C                                   1 * IR SURFACE EMISS PARAM (NOT YET USED)
C               *KNCV*   - INPUT NUMBER OF CLOUD VARIABLES
C                    CURRENTLY 4:   IR FRACIONAL CLOUD COVER
C                                   CLOUD TOP PRESSURE (HPA)
C                                   CLOUD BASE PRESSURE (HPA)
C                                   CLOUD EFF. DROP RADIUS (M) (NOT YET USED)
C               *PPRES* -  PRESSURE LEVELS OF ATM PROF VECTOR (HPA)
C                          (SIZE=KLAPF)
C               *PANGL* -  SATELLITE NADIR VIEW ANGLES (DEG)
C                          (SIZE=KNPF)
C               *PAZIS* -  SATELLITE AZIMUTH/NORTH VIEW ANGLES (DEG)
C                          (SIZE=KNPF)
C               *PANGS* -  SOLAR ZENITH ANGLES AT SURFACE (DEG)
C                          (SIZE=KNPF)
C               *PANGA* -  AZIMUTH ANGLE BETWEEN SOLAR AND VIEW DIRECTIONS
C                          (SIZE=KNPF)
C               *KCLD*  -  INDEX OF CLOUD TYPE.
C                          (SIZE=KNPF)
C               *KSURF* -  SURFACE TYPE INDICES
C                          (SIZE=KNPF)
C               *KSAT* -   SATELLITE INDEX
C               *JPCHAN* - NUMBER OF RADIANCES 
C               *KCHAN* -  ARRAY OF CHANNEL INDICES
C                          (SIZE=JPCHAN)
C                   FOR TOVS: INDEX 1-27 = HIRS 1-20, MSU 1-4, SSU 1-3
C                   FOR ATOVS: INDEX 1-40 = HIRS 1-20, AMSU 1-4
C               *KPROF* -  ARRAY OF PROFILE INDICES
C                          (SIZE=JPCHAN)
C          INPUT VARIABLES:
C               *PAV*  -   ARRAYS OF ATMOSPHERIC PROFILE VARIABLES
C                          (SIZE=KLAPF,KNAV,KNPF)
C               *PSAV* -   ARRAYS OF SURFACE AIR VARIABLES
C                          (SIZE=KNSAV,KNPF)
C               *PSSV* -   ARRAYS OF SURFACE SKIN VARIABLES
C                          (SIZE=KNSSV,KNPF)
C               *PCV*  -   ARRAYS OF CLOUD VARIABLES
C                          (SIZE=KNCV,KNPF)
C          OUTPUT VARIABLES:
C               *PRD*   -  ARRAY OF RADIANCES (MW/M**2/SR/CM**-1)
C                          (SIZE=JPCHAN)
C               *PTB*  -   ARRAY OF BRIGHTNESS TEMPERATURES (K)
C                          (SIZE=JPCHAN)
C               *PRDOV* -  OVERCAST RADIANCES AT EACH FIXED PRESS LEVEL
C                          (SIZE=JPCHAN,KLAPF)
C               *PRDO*  -  OVERCAST RADIANCES AT GIVEN CLOUD-TOP PRESSURE
C                          (SIZE=JPCHAN)
C               *PRDCL* -  COLUMN RADIANCES
C                          (SIZE=2*JPCHAN)
C               *PTBCL* -  COLUMN BRIGHTNESS TEMPERATURES
C                          (SIZE=2*JPCHAN)
C               *PTAU*  -  TRANSMITTANCES FROM EACH FIXED PRESSURE LEVEL
C                          (SIZE=JPCHAN,KLAPF)
C               *PTAUS* -  TRANSMITTANCES FROM SURFACE
C                          (SIZE=JPCHAN)
C               *PEMIV* -  EMISSIVITIES 
C                          (SIZE=JPCHAN)
C               *PRDUP* -  UPWELLING RADIANCES AT TOA
C                          (SIZE=JPCHAN)
C               *PRDDN* -  DOWNWELLING RADIANCES AT SURFACE LEVEL
C                          (SIZE=JPCHAN)
C               *PRDSC* - RADIANCES SCATTERED BY SURFACE AT SURFACE
C                          LEVEL 
C                          (SIZE=JPCHAN)
C     METHOD.
C     -------
C          SEE REFERENCE.
C
C     EXTERNALS.
C     ----------
C          *PRFIN*: SETS UP PROFILE VARIABLES
C          *OPDEP*: CALCULATES OPTICAL DEPTHS
C          *RTTAU*: CALCULATES TRANSMITTANCES ON *RT* MODEL LEVELS
C          *RTINT*: PERFORMS INTEGRATION OF *RT* EQUATION.
C          *SURFA*: CALCULATES SEA SURFACE CONTRIBUTION
C          *BUDTOA*: BUDGET AT THE TOP OF ATMOSPHERE
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176 (FOR TOVS)
C          ECMWF TECH MEM 190 (FOR SSM/I)
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*       23/06/93.
C          L.PHALIPPOU    *ECMWF*       28/03/95.
C
C     MODIFICATIONS.
C     --------------
C L.P. 28/03/95 INCLUDE SEA SURFACE MODEL (FOR SSM/I)
C E.G. 27/08/98 USE OF JPCHAN INSTEAD OF KNCHPF
C
      USE YOMCHAN
      IMPLICIT NONE
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
C
C Inputs
C     
      INTEGER KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV
      INTEGER KSURF(*),KCHAN(*),KPROF(*),KCLD(*)
      INTEGER KSAT,JPCHAN
C      
      REAL PPRES(*),PANGL(*),PAZIS(*),PANGS(*),PANGA(*)
      REAL PAV(JPLAPF,KNAV,*),PSAV(JPNSAV,*)
      REAL PSSV(JPNSSV,*),PCV(JPNCV,*)
C
C Ouputs      
      REAL PRD(*),PTB(*),PRDOV(JPCHPF,*),PRDO(*),PRDCL(*),PTBCL(*)
      REAL PTAU(JPCHPF,*),PTAUS(*)
      REAL PRDUP(JPCHAN),PRDDN(JPCHAN)
      REAL PEMSEA(JPCHAN),PRDSC(JPCHAN)
C
C Local
      INTEGER IFLCW
      REAL ZB(JPCHPF,JPLAPF),ZBA(JPCHPF),ZBS(JPCHPF)
      REAL ZBDT(JPCHPF,JPLAPF),ZBDTR(JPCHPF,JPLAPF),ZFCLD(JPCHPF)
      REAL ZSQWV(JPLEV,JPPF),ZSQQ(JPLEV,JPPF),ZXXM(JPCOFM,JPLEV,JPPF)
      REAL ZXXW(JPCOFW,JPLEV,JPPF),ZXXO(2,JPPF),ZXXCW(2,JPLEV,JPPF)
      REAL ZOPDP(JPCHPF,JPLEV)
      REAL ZEMS(JPCHPF)
      REAL ZPDCM(JPNSL2,JPCHPF),ZWGHT(JPNSL2,JPCHPF)
      REAL ZSUMCM(JPCHPF),ZTAUSZ(JPREF,JPCHPF)
      REAL ZFMCV(JPCHPF),ZEMSRG(JPCHPF),ZEMSFM(JPCHPF)
      REAL ZRDSCR(JPCHPF),ZRDSCF(JPCHPF)
C      
C      
cc      REAL ZTBUP(JPCHPF),ZTBDN(JPCHPF)
cc      REAL ZTBSC(JPCHPF),ZTBSC(JPCHPF)
C
      INTEGER I,J,JJ
C
C     -----------------------------------------------------------------
C*         1.   SET UP
C               --- --
 100  CONTINUE
C 
C*         1.1  SET UP PROFILE VARIABLES.
C
      CALL SPRFIN(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,
     *           PPRES,PANGL,PAZIS,PANGS,PANGA,KCLD,KSURF,KSAT,
     *           PAV,PSAV,PSSV,PCV,
     *           ZSQWV,ZSQQ,ZXXM,ZXXW,ZXXO,ZXXCW,IFLCW)
C     
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTHS.
C               --------- ------- ------
 200  CONTINUE
      CALL SOPDEP(KCHAN,KPROF,JPCHAN,KSAT,
     *           ZOPDP,ZSQQ,ZXXM,ZXXW,ZXXO,ZXXCW,IFLCW)
C     
c      WRITE(6,*) 'OPTICAL DEPTH'
c      WRITE (6,'(40I21)')) (KCHAN(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40I21)')) (KPROF(JJ),JJ=1,NCHAN)
c      DO JJ=1,JPLEV
c        WRITE (6,'(40E21.12)') (ZOPDP(J,JJ),J=1,NCHAN)
c      ENDDO
C
C     -----------------------------------------------------------------
C*         3.   CALCULATE TRANSMITTANCES ON *RT* MODEL LEVELS.
C               --------- -------------- -- ---- ----- ------
 300  CONTINUE
      CALL SRTTAU(KLAPF,KPROF,JPCHAN,ZOPDP,PTAU,PTAUS)
C      
c      WRITE(6,*)     
c      WRITE(6,*) 'TRANSMITTANCE'
c      WRITE (6,'(40I21)')) (KCHAN(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40I21)')) (KPROF(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40E21.12)')) (PTAUS(JJ),JJ=1,NCHAN)
C
C     -----------------------------------------------------------------
C*         4.   INTEGRATE *RT* EQUATION.
C               --------- ---- --------
 400  CONTINUE
      CALL SRTINT(KLAPF,KCHAN,KPROF,KSAT,JPCHAN,
     *           PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,PTAU,PTAUS,
     *           PRDUP,PRDDN,
     *           ZEMS,ZB,ZBA,ZBS,ZBDT,ZBDTR,ZFCLD)
C     
c      WRITE(6,*) 'RADIANCE UP AND DOWN'
c      WRITE (6,'(40I21)') (KCHAN(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40I21)') (KPROF(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40I21)') (PRDUP(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40E21.12)') (PRDDN(JJ),JJ=1,NCHAN)
c      CALL SBRIGV(ZTBUP,PRDUP,KCHAN,JPCHAN,KSAT)
c      CALL SBRIGV(ZTBDN,PRDDN,KCHAN,JPCHAN,KSAT)
c      WRITE(6,*) 'TB UP AND DOWN'
c      WRITE (6,'(40E21.12)') (ZTBUP(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40E21.12)') (ZTBDN(JJ),JJ=1,NCHAN)
      
C
C     -----------------------------------------------------------------
C*         5.   SEA SURFACE CONTRIBUTION
C               --- ------- ------------
 500  CONTINUE
C
      CALL SSURFA (JPCHAN,ZBS,PRDDN,PTAUS,KNPF,KPROF,KCHAN,KSAT,
     .            ZPDCM,ZWGHT,ZSUMCM,ZTAUSZ,
     .            ZFMCV,ZEMSRG,ZEMSFM,PEMSEA,
     .            ZRDSCR,ZRDSCF,PRDSC)
C
c      WRITE(6,*)     
c      WRITE(6,*) 'EMISSIVITY'
c      WRITE (6,'(40I21)') (KCHAN(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40I21)') (KPROF(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40E21.12)') (PEMSEA(JJ),JJ=1,NCHAN)
c      WRITE(6,*)     
c      WRITE(6,*) 'SCATTERED RADIANCE'
c      WRITE (6,'(40E21.12)') (PRDSC(JJ),JJ=1,NCHAN)
c      CALL SBRIGV(ZTBSC,PRDSC,KCHAN,JPCHAN,KSAT)
c      WRITE(6,*)     
c      WRITE(6,*) 'SCATTERED TB'
c      WRITE (6,'(40E21.12)') (ZTBSC(JJ),JJ=1,NCHAN)
C
C     -----------------------------------------------------------------
C*         6.   BUDGET AT TOA
C               ------ -- ---
 600  CONTINUE
      CALL SBUDTOA (JPCHAN,ZBS,PRDUP,PTAUS,KPROF,KCHAN,KSAT,
     .             PEMSEA,PRDSC,
     .             PRDCL,PTBCL) 
C     
c      WRITE(6,*)     
c      WRITE(6,*) 'RADIANCES'
c      WRITE (6,'(40I14)') (KCHAN(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40I14)') (KPROF(JJ),JJ=1,NCHAN)
c      WRITE (6,'(40E12.5)') (PRDCL(JJ),JJ=1,NCHAN)
c      WRITE(6,*) 'TB''s'
c      WRITE (6,'(40F12.5)') (PTBCL(JJ),JJ=1,NCHAN)
C
      RETURN
      END




