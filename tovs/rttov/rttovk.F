      SUBROUTINE RTTOVK(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *                 KCHAN,KPROF,KNCHPF,
     *                 KINRAD,KSAT)
C
C**** *RTTOVK* - K OF VECTORISED *RT* MODEL FOR TOVS.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE
C          TO COMPUTE MULTI-CHANNEL TOVS RADIANCES AND BRIGHTNESS
C          TEMPERATURES FOR MANY PROFILES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTOVK(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,*
C    *                 KCHAN,KPROF,KNCHPF,                  *
C    *                 KINRAD,KSAT)          *
C               *PROF*  - OUTPUT K OF PROF5
C               *PROF5* - INPUT OF PROFILE VECTORS (*KLENPF,KNPF*)
C                    EACH VECTOR:
C                    1-40: TEMPERATURE IN *K* AT 40 STD PRESS LEVELS
C                          (DEFINED IN ROUTINE *RTTVI*)
C                    41-55: LN(SPECIFIC HUMIDITY IN G/KG) AT THE 15
C                           LOWEST STD PRESS LEVELS
C                    56: SURFACE AIR TEMPERATURE IN *K*
C                    57: LN(SURFACE SPECIFIC HUMIDITY IN G/KG)
C                    58: SURFACE SKIN TEMPERATURE IN *K*
C                    59: SURFACE PRESSURE IN MB
C                    60: TOTAL COLUMN OZONE AMOUNT IN *D*OBSON UNITS
C                    61: CLOUD TOP PRESSURE IN MB
C                    62: FRACTIONAL (*IR*) CLOUD COVER
C                    63: MICROWAVE SURFACE EMISSIVITY (AT 50.3 *GH*Z)
C                    64-66: NOT USED, RESERVED FOR MORE MICROWAVE
C                           SURFACE EMISSIVITY PARAMETERS
C                    67: TOTAL COLUMN CLOUD LIQUID WATER IN MM
C                        (NOT CURRENTLY USED)
C               *KNPF*  -  INPUT NUMBER OF PROFILE VECTORS
C               *KLENPF* - INPUT LENGTH OF EACH PROFILE VECTOR
C               *PANGL* -  INPUT SATELLITE NADIR ANGLES (*KNPF*)
C               *PANGS* -  INPUT SOLAR ZENITH ANGLES (*KNPF*)
C               *KSURF* -  INPUT SURFACE TYPE INDICES (*KNPF*)
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES (*KNCHPF*)
C                   INDEX 1-27 = HIRS 1-20, MSU 1-4, SSU 1-3
C                   *** !!! NOTE *** CHANGE FOR VERSION 2
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES (*KNCHPF*)
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (=CHANS*PROFS USED)
C               *KINRAD* - INPUT SWITCH: 1=RADS 2=BR.TEMPS
C               *KSAT* -   INPUT SATELLITE INDEX
C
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
C          *RTINTK*: K OF INTEGRATION OF *RT* EQUATION.
C          *RTTAUK*: K OF CALC OF TRANSMITTANCES ON *RT* MODEL LEVELS
C          *OPDEPK*: K OF CALCULATION OF OPTICAL DEPTHS
C          *PRFINK*: K OF SET-UP OF PROFILE VARIABLES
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
C          10/8/92.  REINTRODUCE CLEAR OF UNIINITIALISED ARRAYS.
C          13/8/92.  FOR VERSION 2.
C             KSAT ADDED TO ARGUMENT LIST; SSU INCLUDED;
C             INTERNAL CHANGES TO MOVE BIG ARRAYS FROM COMMONS TO
C             ARGUMENTS AND TO INTRODUCE TASKCOMMONS.
C             ALSO, DIRECT CALC REPEATED AT BEGINNING OF K CODE.
C
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
#include "cparam.h"
#include "xxtauk.h"
#include "prfvark.h"
#include "surfk.h"
#include "ircldk.h"
#include "rtstork.h"
#include "optdepk.h"
#include "transk.h"
C
      REAL EMS(NJPCHPF),EMS5(NJPCHPF)
      REAL PROF(KLENPF,*),PROF5(KLENPF,*),PANGL(*),PANGS(*)
      REAL PRAD(NJPCHPF),PTB(NJPCHPF),PRAD5(NJPCHPF),PTB5(NJPCHPF)
      INTEGER KSURF(*),KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         0.   REPEAT DIRECT CALCULATION AND INITIALISE ARRAYS.
C               ------ ------ ----------- --- ---------- ------
      CALL PRFIN(PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,
     *   SQWVA5,SQQ5,XXM5,XXW5,XXO5)
      CALL OPDEP(KCHAN,KPROF,KNCHPF,KSAT,OPDP5,OPDPREF5,
     *           SQQ5,XXM5,XXW5,XXO5)
      CALL RTTAU(KPROF,KNCHPF,OPDP5,TAU5,TAUSF5)
      CALL RTINT(KCHAN,KPROF,KNCHPF,PRAD5,PTB5,KSAT,
     *   EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *   RADCL5,TBCL5)
C
      XXM(:,:,1:KNCHPF)=0.
      XXW(:,:,1:KNCHPF)=0.
      XXO (:,1:KNCHPF)=0.
      SQQ (:,1:KNCHPF)=0.
      WMIX(:,1:KNCHPF)=0.
      TEMP(:,1:KNCHPF)=0.
      FRACPS(1:KNCHPF)=0.
      FRACPC(1:KNCHPF)=0.
      CLDF  (1:KNCHPF)=0.
      TA    (1:KNCHPF)=0.
      TS    (1:KNCHPF)=0.
      EMSMW(:,1:KNCHPF)=0.
      B   (1:KNCHPF,:)=0.
      BDT (1:KNCHPF,:)=0.
      BDTR(1:KNCHPF,:)=0.
      TAU (1:KNCHPF,:)=0.
C
C          INITIALISE K-CALCULATION
      DO 10 J=1,KNCHPF
           PRAD(J)=1.
           PTB(J)=1.
 10   CONTINUE
C
C     -----------------------------------------------------------------
C*         4.   INTEGRATE *RT* EQUATION.
C               --------- ---- --------
 400  CONTINUE
      CALL RTINTK(KCHAN,KPROF,KNCHPF,PRAD,PTB,PRAD5,PTB5,KINRAD,
     *KSAT,EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL,
     *EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *RADCL5,TBCL5)
C
C     -----------------------------------------------------------------
C*         3.   CALCULATE TRANSMITTANCES ON *RT* MODEL LEVELS.
C               --------- -------------- -- ---- ----- ------
 300  CONTINUE
      CALL RTTAUK(KPROF,KNCHPF,OPDP,TAU,TAUSFC,
     *                                OPDP5,TAU5,TAUSF5)
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTHS.
C               --------- ------- ------
 200  CONTINUE
      CALL OPDEPK(KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,XXM,XXW,XXO,
     *                   OPDP5,OPDPREF5,SQQ5,XXM5,XXW5,XXO5)
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE VARIABLES.
C               --- -- ------- ---------
 100  CONTINUE
      CALL PRFINK(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KPROF,KNCHPF,
     *           KSAT,SQWVAP,SQQ,XXM,XXW,XXO,SQWVA5,SQQ5,XXM5,XXW5,XXO5)
C
C     -----------------------------------------------------------------
C
      RETURN
      END



