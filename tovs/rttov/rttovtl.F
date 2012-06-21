      SUBROUTINE RTTOVTL(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *                 KCHAN,KPROF,KNCHPF,
     *                 PRAD,PTB,KSAT)
C
C**** *RTTOVTL* - TL OF VECTORISED *RT* MODEL FOR TOVS.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE
C          TO COMPUTE MULTI-CHANNEL TOVS RADIANCES AND BRIGHTNESS
C          TEMPERATURES FOR MANY PROFILES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTOVTL(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,*
C    *                 KCHAN,KPROF,KNCHPF,                  *
C    *                 PRAD,PTB,KSAT)                 *
C               *PROF*  -  INPUT TL OF PROF5
C               *PROF5* -  INPUT PROFILE VECTORS (*KLENPF,KNPF*)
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
C               *PRAD*  -  OUTPUT ARRAY OF TL OF RADIANCES (*KNCHPF*)
C               *PTB*  -   OUTPUT ARRAY OF TL OF BR TEMPS (*KNCHPF*)
C               *KSAT* -   INPUT SATELLITE INDEX
C
C     METHOD.
C     -------
C          SEE REFERENCE.
C
C     EXTERNALS.
C     ---------
C          *PRFIN*: SETS UP PROFILE VARIABLES
C          *OPDEP*: CALCULATES OPTICAL DEPTHS
C          *RTTAU*: CALCULATES TRANSMITTANCES ON *RT* MODEL LEVELS
C          *RTINT*: PERFORMS INTEGRATION OF *RT* EQUATION.
C          *PRFINTL*: TL OF SET-UP OF PROFILE VARIABLES
C          *OPDEPTL*: TL OF CALCULATION OF OPTICAL DEPTHS
C          *RTTAUTL*: TL OF CALC OF TRANSMITTANCES ON *RT* MODEL LEVELS
C          *RTINTTL*: TL OF INTEGRATION OF *RT* EQUATION.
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
C          NONE.
C          13/8/92.  FOR VERSION 2.
C             KSAT ADDED TO ARGUMENT LIST; SSU INCLUDED;
C             INTERNAL CHANGES TO MOVE BIG ARRAYS FROM COMMONS TO
C             ARGUMENTS AND TO INTRODUCE TASKCOMMONS.
C             ALSO, DIRECT CALC REPEATED AT BEGINNING OF TL CODE.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
#include "cparam.h"
#include "xxtautl.h"
#include "prfvartl.h"
#include "surftl.h"
#include "ircldtl.h"
#include "rtstortl.h"
#include "optdeptl.h"
#include "transtl.h"
C
      REAL EMS(NJPCHPF),EMS5(NJPCHPF)
      REAL PROF(KLENPF,*),PROF5(KLENPF,*),PANGL(*),PANGS(*)
      REAL PRAD(*),PTB(*),PRAD5(NJPCHPF),PTB5(NJPCHPF)
      INTEGER KSURF(*),KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         0.   REPEAT DIRECT CALCULATION.
C               ------ ------ -----------
      CALL PRFIN(PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,
     *   SQWVA5,SQQ5,XXM5,XXW5,XXO5)
      CALL OPDEP(KCHAN,KPROF,KNCHPF,KSAT,OPDP5,OPDPREF5,
     *           SQQ5,XXM5,XXW5,XXO5)
      CALL RTTAU(KPROF,KNCHPF,OPDP5,TAU5,TAUSF5)
      CALL RTINT(KCHAN,KPROF,KNCHPF,PRAD5,PTB5,KSAT,
     *   EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *   RADCL5,TBCL5)
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE VARIABLES.
C               --- -- ------- ---------
 100  CONTINUE
      CALL PRFINTL(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,
     *            SQWVAP,SQQ,XXM,XXW,XXO,SQWVA5,SQQ5,XXM5,XXW5,XXO5)
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTHS.
C               --------- ------- ------
 200  CONTINUE
      CALL OPDEPTL(KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,XXM,XXW,XXO,
     *                   OPDP5,OPDPREF5,SQQ5,XXM5,XXW5,XXO5)
C
C     -----------------------------------------------------------------
C*         3.   CALCULATE TRANSMITTANCES ON *RT* MODEL LEVELS.
C               --------- -------------- -- ---- ----- ------
 300  CONTINUE
      CALL RTTAUTL(KPROF,KNCHPF,OPDP,TAU,TAUSFC,
     *                                OPDP5,TAU5,TAUSF5)
C
C     -----------------------------------------------------------------
C*         4.   INTEGRATE *RT* EQUATION.
C               --------- ---- --------
 400  CONTINUE
      CALL RTINTTL(KCHAN,KPROF,KNCHPF,PRAD,PTB,PRAD5,PTB5,
     *KSAT,EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL,
     *EMS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *RADCL5,TBCL5)
C
C     -----------------------------------------------------------------
C
      RETURN
      END



