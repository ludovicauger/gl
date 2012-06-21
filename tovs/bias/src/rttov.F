      SUBROUTINE RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *                 KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT)
C
C**** *RTTOV* - VECTORISED *RT* MODEL FOR TOVS.
C
C     PURPOSE.
C     --------
C          TO COMPUTE MULTI-CHANNEL TOVS RADIANCES AND BRIGHTNESS
C          TEMPERATURES FOR MANY PROFILES.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,*
C    *                 KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT)    *
C               *PROF*  -  INPUT PROFILE VECTORS (*KLENPF,KNPF*)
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
C               *PRAD*  -  OUTPUT ARRAY OF RADIANCES (*KNCHPF*)
C                              IN MW/M**2/SR/(CM**-1)
C               *PTB*  -   OUTPUT ARRAY OF BRIGHTNESS TEMPS IN K (*KNCHPF*)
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
C          13/8/92.  FOR VERSION 2.
C             KSAT ADDED TO ARGUMENT LIST; SSU INCLUDED;
C             INTERNAL CHANGES TO MOVE BIG ARRAYS FROM COMMONS TO
C             ARGUMENTS AND TO INTRODUCE TASKCOMMONS
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
#include "cparam.h"
#include "xxtau.h"
#include "optdep.h"
#include "trans.h"
#include "rtstor.h"
C
      REAL EMS(NJPCHPF)
      REAL PROF(KLENPF,*),PANGL(*),PANGS(*)
      REAL PRAD(*),PTB(*)
      INTEGER KSURF(*),KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE VARIABLES.
C               --- -- ------- ---------

 100  CONTINUE
      CALL PRFIN(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,
     *                 SQWVAP,SQQ,XXM,XXW,XXO)
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTHS.
C               --------- ------- ------
 200  CONTINUE
      CALL OPDEP(KCHAN,KPROF,KNCHPF,KSAT,OPDP,OPDPREF,SQQ,XXM,XXW,XXO)
C
C     -----------------------------------------------------------------
C*         3.   CALCULATE TRANSMITTANCES ON *RT* MODEL LEVELS.
C               --------- -------------- -- ---- ----- ------
 300  CONTINUE
      CALL RTTAU(KPROF,KNCHPF,OPDP,TAU,TAUSFC)
C
C     -----------------------------------------------------------------
C*         4.   INTEGRATE *RT* EQUATION.
C               --------- ---- --------
 400  CONTINUE
      CALL RTINT(KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT,
     *EMS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL)
C
C     -----------------------------------------------------------------
C
      RETURN
      END



