      SUBROUTINE SRTSSMIK(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,
     *                  PPRES,PANGL,PAZIS,PANGS,PANGA,KCLD,KSURF,
     *                  KSAT,JPCHAN,KCHAN,KPROF,
     *                  PAV,PSAV,PSSV,PCV,
     *                  PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,
     *                  PTAU,PTAUS,
     *                  PEMSEA,PRDUP,PRDDN,PRDSC,
     *                  PAV5,PSAV5,PSSV5,PCV5,
     *                  PRD5,PTB5,PRDOV5,PRDO5,PRDCL5,PTBCL5,
     *                  PTAU5,PTAUS5,
     *                  PEMSEA5,PRDUP5,PRDDN5,PRDSC5)
C
C**** *RTSSMIK* -  K OF FAST *RT* MODEL FOR SSM/I.
C
C     PURPOSE.
C     --------
C          TO COMPUTE MULTI-CHANNEL ATOVS RADIANCES AND BRIGHTNESS
C          TEMPERATURES FOR MANY PROFILES.
C
C**   INTERFACE.
C     ----------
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
C          INPUT TL VARIABLES:
C               *PAV*  -   TL OF PAV5
C               *PSAV* -   TL OF PSAV5
C               *PSSV* -   TL OF PSSV5
C               *PCV*  -   TL OF PCV5
C          INPUT VARIABLES:
C               *PAV5*  -   ARRAYS OF ATMOSPHERIC PROFILE VARIABLES
C                          (SIZE=KLAPF,KNAV,KNPF)
C               *PSAV5* -   ARRAYS OF SURFACE AIR VARIABLES
C                          (SIZE=KNSAV,KNPF)
C               *PSSV5* -   ARRAYS OF SURFACE SKIN VARIABLES
C                          (SIZE=KNSSV,KNPF)
C               *PCV5*  -   ARRAYS OF CLOUD VARIABLES
C                          (SIZE=KNCV,KNPF)
C          OUTPUT VARIABLES:
C               *PRD5*   -  ARRAY OF RADIANCES (MW/M**2/SR/CM**-1)
C                          (SIZE=JPCHAN)
C               *PTB5*  -   ARRAY OF BRIGHTNESS TEMPERATURES (K)
C                          (SIZE=JPCHAN)
C               *PRDOV5* -  OVERCAST RADIANCES AT EACH FIXED PRESS LEVEL
C                          (SIZE=JPCHAN,KLAPF)
C               *PRDO5*  -  OVERCAST RADIANCES AT GIVEN CLOUD-TOP PRESSURE
C                          (SIZE=JPCHAN)
C               *PRDCL5* -  COLUMN RADIANCES
C                          (SIZE=2*JPCHAN)
C               *PTBCL5* -  COLUMN BRIGHTNESS TEMPERATURES
C                          (SIZE=2*JPCHAN)
C               *PTAU5*  -  TRANSMITTANCES FROM EACH FIXED PRESSURE LEVEL
C                          (SIZE=JPCHAN,KLAPF)
C               *PTAUS5* -  TRANSMITTANCES FROM SURFACE
C                          (SIZE=JPCHAN)
C               *PEMIV5* -  EMISSIVITIES V POLAR
C                          (SIZE=JPCHAN)
C               *PEMIH5* -  EMISSIVITIES H POLAR
C                          (SIZE=JPCHAN)
C               *PRDUP5* -  UPWELLING RADIANCES AT TOA
C                          (SIZE=JPCHAN)
C               *PRDDN5* -  DOWNWELLING RADIANCES AT SURFACE LEVEL
C                          (SIZE=JPCHAN)
C               *PRDSCV5* - RADIANCES SCATTERED BY SURFACE AT SURFACE
C                          LEVEL IN V POLAR
C                          (SIZE=JPCHAN)
C               *PRDSCH5* - RADIANCES SCATTERED BY SURFACE AT SURFACE
C                          LEVEL IN H POLAR
C                          (SIZE=JPCHAN)
C
C          OUTPUT TL VARIABLES:
C               *PRD5*   -  TL OF PRD
C               *PTB5*   -  TL OF PTB
C               *PRDOV5* -  TL OF PRDOV
C               *PRDO5*  -  TL OF PRDO
C               *PRDCL5* -  TL OF PRBCL
C               *PTBCL5* -  TL OF PTBCL
C               *PTAU5*  -  TL OF PTAU
C               *PTAUS5* -  TL OF PTAUS
C               *PEMIV5* -  TL OF PEMIV
C               *PEMIH5* -  TL OF PEMIH
C               *PRDUP5* -  TL OF PRDUP
C               *PRDDN5* -  TL OF PRDDN
C               *PRDSCV5* - TL OF PRDSCV
C               *PRDSCH5* - TL OF PRDSCH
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
C          L.PHALIPPOU    *ECMWF*       26/04/95.
C
C     MODIFICATIONS.
C     --------------
C L.P. 28/03/95 INCLUDE SEA SURFACE MODEL (FOR SSM/I)
C E.G. 27/08/98 USE OF JPCHAN INSTEAD OF KNCHPF
C
      IMPLICIT NONE
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sircldk.h"
#include "Sprfvark.h"
#include "Ssurfk.h"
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
      REAL PAV5(JPLAPF,KNAV,*),PSAV5(JPNSAV,*)
      REAL PSSV5(JPNSSV,*),PCV5(JPNCV,*)
C
C Ouputs      
      REAL PRD(*),PTB(*),PRDOV(JPCHPF,*),PRDO(*),PRDCL(*),PTBCL(*)
      REAL PTAU(JPCHPF,*),PTAUS(*)
      REAL PRDUP(JPCHAN),PRDDN(JPCHAN)
      REAL PEMSEA(JPCHAN),PRDSC(JPCHAN)
C
      REAL PRD5(*),PTB5(*),PRDOV5(JPCHPF,*),PRDO5(*),PRDCL5(*),PTBCL5(*)
      REAL PTAU5(JPCHPF,*),PTAUS5(*)
      REAL PRDUP5(JPCHAN),PRDDN5(JPCHAN)
      REAL PEMSEA5(JPCHAN),PRDSC5(JPCHAN)
C
C Local
      INTEGER IFLCW
      REAL ZB(JPCHPF,JPLAPF),ZBA(JPCHPF),ZBS(JPCHPF)
      REAL ZBDT(JPCHPF,JPLAPF),ZBDTR(JPCHPF,JPLAPF),ZFCLD(JPCHPF)
      REAL ZSQWV(JPLEV,JPCHPF),ZSQQ(JPLEV,JPCHPF)
      REAL ZXXM(JPCOFM,JPLEV,JPCHPF),ZXXW(JPCOFW,JPLEV,JPCHPF)
      REAL ZXXO(2,JPCHPF),ZXXCW(2,JPLEV,JPCHPF)
      REAL ZOPDP(JPCHPF,JPLEV)
      REAL ZEMS(JPCHPF)
      REAL ZFMCV(JPCHPF),ZEMSRG(JPCHPF),ZEMSFM(JPCHPF)
      REAL ZRDSCR(JPCHPF),ZRDSCF(JPCHPF)
C      
      INTEGER IFLCW5
      INTEGER ILEN
      REAL ZB5(JPCHPF,JPLAPF),ZBA5(JPCHPF),ZBS5(JPCHPF)
      REAL ZBDT5(JPCHPF,JPLAPF),ZBDTR5(JPCHPF,JPLAPF),ZFCLD5(JPCHPF)
      REAL ZSQWV5(JPLEV,JPPF),ZSQQ5(JPLEV,JPPF),ZXXM5(JPCOFM,JPLEV,JPPF)
      REAL ZXXW5(JPCOFW,JPLEV,JPPF),ZXXO5(2,JPPF),ZXXCW5(2,JPLEV,JPPF)
      REAL ZOPDP5(JPCHPF,JPLEV)
      REAL ZEMS5(JPCHPF)
      REAL ZFMCV5(JPCHPF),ZEMSRG5(JPCHPF),ZEMSFM5(JPCHPF)
      REAL ZRDSCR5(JPCHPF),ZRDSCF5(JPCHPF)
      REAL ZPDCM5(JPNSL2,JPCHPF),ZWGHT5(JPNSL2,JPCHPF)
      REAL ZSUMCM5(JPCHPF), ZTAUSZ5(JPREF,JPCHPF)
C      
C      
C     -----------------------------------------------------------------
C*         0.   REPEAT DIRECT CALCULATION
C               ------ ------ -----------
      CALL SPRFIN(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,
     *           PPRES,PANGL,PAZIS,PANGS,PANGA,KCLD,KSURF,KSAT,
     *           PAV5,PSAV5,PSSV5,PCV5,
     *           ZSQWV5,ZSQQ5,ZXXM5,ZXXW5,ZXXO5,ZXXCW5,IFLCW5)
C     
      CALL SOPDEP(KCHAN,KPROF,JPCHAN,KSAT,
     *           ZOPDP5,ZSQQ5,ZXXM5,ZXXW5,ZXXO5,ZXXCW5,IFLCW5)
C     
      CALL SRTTAU(KLAPF,KPROF,JPCHAN,ZOPDP5,PTAU5,PTAUS5)
C      
      CALL SRTINT(KLAPF,KCHAN,KPROF,KSAT,JPCHAN,
     *           PRD5,PTB5,PRDOV5,PRDO5,PRDCL5,PTBCL5,PTAU5,PTAUS5,
     *           PRDUP5,PRDDN5,
     *           ZEMS5,ZB5,ZBA5,ZBS5,ZBDT5,ZBDTR5,ZFCLD5)
C
      CALL SSURFA (JPCHAN,ZBS5,PRDDN5,PTAUS5,KNPF,KPROF,KCHAN,KSAT,
     .            ZPDCM5,ZWGHT5,ZSUMCM5,ZTAUSZ5,
     .            ZFMCV5,ZEMSRG5,ZEMSFM5,PEMSEA5,
     .            ZRDSCR5,ZRDSCF5,PRDSC5)
C
      CALL SBUDTOA (JPCHAN,ZBS5,PRDUP5,PTAUS5,KPROF,KCHAN,KSAT,
     .             PEMSEA5,PRDSC5,
     .             PRDCL5,PTBCL5) 

C
C     CLEAR K INTERNAL VARIABLES
C
      ILEN=JPCHPF*KLAPF
      CALL SACLEAR(ZB,ILEN)
      CALL SACLEAR(ZBDT,ILEN)
      CALL SACLEAR(ZBDTR,ILEN)
      ILEN=JPCHPF
      CALL SACLEAR(ZBA,ILEN)
      CALL SACLEAR(ZBS,ILEN)
      CALL SACLEAR(ZFCLD,ILEN)
      CALL SACLEAR(ZEMS,ILEN)
      CALL SACLEAR(ZFMCV,ILEN)
      CALL SACLEAR(ZEMSRG,ILEN)
      CALL SACLEAR(ZEMSFM,ILEN)
      CALL SACLEAR(ZRDSCR,ILEN)
      CALL SACLEAR(ZRDSCF,ILEN)
      ILEN=JPCHPF*JPLEV
      CALL SACLEAR(ZOPDP,ILEN)
      ILEN=JPLEV*JPCHAN
      CALL SACLEAR(ZSQWV,ILEN)
      CALL SACLEAR(ZSQQ,ILEN)
      ILEN=JPCOFM*JPLEV*JPCHAN
      CALL SACLEAR(ZXXM,ILEN)
      ILEN=JPCOFW*JPLEV*JPCHAN
      CALL SACLEAR(ZXXW,ILEN)
      ILEN=2*JPCHAN
      CALL SACLEAR(ZXXO,ILEN)
      ILEN=2*JPLEV*JPCHAN
      CALL SACLEAR(ZXXCW,ILEN)
      ILEN=JPLAPF*JPCHAN
      CALL SACLEAR(TEMP,ILEN)
      CALL SACLEAR(WMIX,ILEN)
      CALL SACLEAR(OMIX,ILEN)
      CALL SACLEAR(CLW,ILEN)
      ILEN=JPCHAN
      CALL SACLEAR(SURFP,ILEN)
      CALL SACLEAR(SURFW,ILEN)
      CALL SACLEAR(TA,ILEN)
      CALL SACLEAR(WMIXS,ILEN)
      CALL SACLEAR(OMIXS,ILEN)
      CALL SACLEAR(CLWS,ILEN)
      CALL SACLEAR(TS,ILEN)
      CALL SACLEAR(EMSIR,ILEN)
      CALL SACLEAR(CLDF,ILEN)
      CALL SACLEAR(CLDPT,ILEN)
      CALL SACLEAR(CLDPB,ILEN)
      CALL SACLEAR(CLDER,ILEN)
      CALL SACLEAR(TOTO,ILEN)
      CALL SACLEAR(FRCPT,ILEN)
      CALL SACLEAR(FRCPB,ILEN)
      CALL SACLEAR(FRCPS,ILEN)
      ILEN=4*JPCHAN
      CALL SACLEAR(EMSMW,ILEN)

C     -----------------------------------------------------------------
C*         6.   BUDGET AT TOA
C               ------ -- ---
 600  CONTINUE
      CALL SBUDTOAK  (JPCHAN,ZBS,PRDUP,PTAUS,KPROF,KCHAN,KSAT,
     .               PEMSEA,PRDSC,
     .               PRDCL,PTBCL,
     .               ZBS5,PRDUP5,PTAUS5,
     .               PEMSEA5,PRDSC5,
     .               PRDCL5,PTBCL5) 
C     
C     -----------------------------------------------------------------
C*         5.   SEA SURFACE CONTRIBUTION
C               --- ------- ------------
 500  CONTINUE
C
      CALL SSURFAK  (JPCHAN,ZBS,PRDDN,PTAUS,KNPF,KPROF,KCHAN,KSAT,
     .              ZFMCV,ZEMSRG,ZEMSFM,PEMSEA,
     .              ZRDSCR,ZRDSCF,PRDSC,
     .              ZBS5,PRDDN5,PTAUS5,
     .              ZPDCM5,ZWGHT5,ZSUMCM5,ZTAUSZ5, 
     .              ZFMCV5,ZEMSRG5,ZEMSFM5,PEMSEA5,
     .              ZRDSCR5,ZRDSCF5,PRDSC5)
C
C     -----------------------------------------------------------------
C*         4.   INTEGRATE *RT* EQUATION.
C               --------- ---- --------
 400  CONTINUE
      CALL SRTINTK(KLAPF,KCHAN,KPROF,KSAT,JPCHAN,
     *             PRD,PTB,PRDOV,PRDO,PRDCL,PTBCL,PTAU,PTAUS,
     *             PRDUP,PRDDN,
     *             ZEMS,ZB,ZBA,ZBS,ZBDT,ZBDTR,ZFCLD,
     *             PRD5,PTB5,PRDOV5,PRDO5,PRDCL5,PTBCL5,PTAU5,PTAUS5,
     *             PRDUP5,PRDDN5,
     *             ZEMS5,ZB5,ZBA5,ZBS5,ZBDT5,ZBDTR5,ZFCLD5)
C     
C
C     -----------------------------------------------------------------
C*         3.   CALCULATE TRANSMITTANCES ON *RT* MODEL LEVELS.
C               --------- -------------- -- ---- ----- ------
 300  CONTINUE
      CALL SRTTAUK(KLAPF,KPROF,JPCHAN,ZOPDP,PTAU,PTAUS,
     *             ZOPDP5,PTAU5,PTAUS5)
C      
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTHS.
C               --------- ------- ------
 200  CONTINUE
      CALL SOPDEPK(KCHAN,KPROF,JPCHAN,KSAT,
     *             ZOPDP,ZSQQ,ZXXM,ZXXW,ZXXO,ZXXCW,
     *             ZOPDP5,ZSQQ5,ZXXM5,ZXXW5,ZXXO5,ZXXCW5,IFLCW5)
C     
C
C     -----------------------------------------------------------------
C*         1.   SET UP
C               --- --
 100  CONTINUE
C 
C*         1.1  SET UP PROFILE VARIABLES.
C
      CALL SPRFINK(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,KPROF,JPCHAN,
     *             PPRES,PANGL,PAZIS,PANGS,PANGA,KCLD,KSURF,KSAT,
     *             PAV,PSAV,PSSV,PCV,
     *             ZSQWV,ZSQQ,ZXXM,ZXXW,ZXXO,ZXXCW,
     *             PAV5,PSAV5,PSSV5,PCV5,
     *             ZSQWV5,ZSQQ5,ZXXM5,ZXXW5,ZXXO5,ZXXCW5,IFLCW5)
C     
C
C     -----------------------------------------------------------------
      RETURN
      END




