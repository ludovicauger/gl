      SUBROUTINE RTTOVAD(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,PAV,PSAV,PSSV,PCV,PEMIS,PAV5,PSAV5,PSSV5,PCV5,PEMIS5,
     * PRAD,PTB,KINRAD,IFAIL)
C
C**** *RTTOVAD* - AD OF VECTORISED *RT* MODEL FOR TOVS.
C
C     PURPOSE.
C     --------
C          AD OF ROUTINE
C          TO COMPUTE MULTI-CHANNEL TOVS RADIANCES AND BRIGHTNESS
C          TEMPERATURES FOR MANY PROFILES.
C
C**   INTERFACE.
C     ----------
C     CALL RTTOVAD(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
C    * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
C    * KPROF,PAV,PSAV,PSSV,PCV,PEMIS,PAV5,PSAV5,PSSV5,PCV5,PEMIS5,
C    * PRAD,PTB,KINRAD,IFAIL)
C
C  The terms "constant" and "variable" are employed here in the sense used in 
C  variational analysis, i.e. an input variable is a parameter with respect to 
C  which a gradient will be calculated in the associated
C  tangent linear (TL) and adjoint (AD) routines. 
C
C     Input constants
C          KNPF           number of profiles(no restriction affects memory requirements)
C          KLENPF         length of atmospheric profile vectors 
C          KNAV           number of atmospheric profile variables 
C          KNSAV          number of surface air variables 
C          KNSSV          number of surface skin variables
C          KNCV           number of cloud variables 
C          PPRES(KLENPF)  pressure levels (hPa) of atmospheric profile
C          PANGL(KNPF)    satellite local zenith angle (deg) (in 1B dataset)
C          PANGA(KNPF)    satellite local azimuth angle (deg) (in 1B dataset)
C          PANGS(KNPF)    solar zenith angle at surface (deg) (in 1B dataset)
C          PANGSA(KNPF)   relative satellite solar azimuth angle.
C          PGRODY(6,KNPF) grody type microwave emissivity coeffs
C          KSURF(KNPF)    surface type index
C          KSAT           satellite index (see RTTVI)
C          KNCHPF         number of output radiances (= channels used * profiles) 
C          KCHAN(KNCHPF)  channel indices (for output vectors)
C          KPROF(KNCHPF)  profile indices (for output vectors)
C          KINRAD                   Input switch: 1=RADS 2=BR.TEMPS
C     
C     Output AD profiles variables (ie gradients)
C          PAV(KLENPF,KNAV,KNPF)         atmospheric profile variables
C          PSAV(KNSAV,KNPF)              surface air variables
C          PSSV(KNSSV,KNPF)              surface skin variables
C          PCV(KNCV,KNPF)           cloud variables (do we keep this option?)
C          PEMIS(KNCHPF)            AD of surface emissivities
C
C     Input profile variables 
C          PAV5(KLENPF,KNAV,KNPF)         atmospheric profile variables
C          PSAV5(KNSAV,KNPF)              surface air variables
C          PSSV5(KNSSV,KNPF)              surface skin variables
C          PCV5(KNCV,KNPF)           cloud variables (do we keep this option?)
C          PEMIS5(KNCHPF)           surface emissivities
C
C     Output constants
C          IFAIL(KNPF,KNSAT)       return flag 
C                                  0 = input profile OK
C                               11-19 = outside profile limits
C                                  11 =  temp profile
C                                  12 =  specific humidity profile
C                                  13 =  ozone profile
C                                  14 =  surface temp profile
C                                  15 =  surface specific humidity profile
C                                  16 =  surface wind 
C                               20-29 = unphysical profile 
C                                  20 =  input pressure levels wrong
C                                  21 =  temp profile
C                                  22 =  specific humidity profile
C                                  23 =  ozone profile
C                                  24 =  surface temp profile
C                                  25 =  surface specific humidity profile
C                                  26 =  surface wind 
C                                  27 =  surface pressure
C
C     Output variables (ie gradients)
C          PRAD(KNCHPF)             AD radiances (mW/cm-1/ster/sq.m)
C          PTB(KNCHPF)              AD brightness temperatures (degK)
C
C     METHOD.
C     -------
C          SEE Saunders et al QJ 1999 (submitted)
C
C     EXTERNALS.
C     ---------
C          *PRFIN*: SETS UP PROFILE VARIABLES
C          *OPDEP*: CALCULATES OPTICAL DEPTHS
C          *RTTAU*: CALCULATES TRANSMITTANCES ON *RT* MODEL LEVELS
C          *RTINT*: PERFORMS INTEGRATION OF *RT* EQUATION.
C          *PRFINAD*: AD OF SET-UP OF PROFILE VARIABLES
C          *OPDEPAD*: AD OF CALCULATION OF OPTICAL DEPTHS
C          *RTTAUAD*: AD OF CALC OF TRANSMITTANCES ON *RT* MODEL LEVELS
C          *RTINTAD*: AD OF INTEGRATION OF *RT* EQUATION.
C
C     EXTERNALS.
C     ----------
C          *PRFIN*: SETS UP PROFILE VARIABLES
C          *OPDEP*: CALCULATES OPTICAL DEPTHS
C          *RTTAU*: CALCULATES TRANSMITTANCES ON *RT* MODEL LEVELS
C          *RTINT*: PERFORMS INTEGRATION OF *RT* EQUATION.
C          *RTINTAD*: AD OF INTEGRATION OF *RT* EQUATION.
C          *RTTAUAD*: AD OF CALC OF TRANSMITTANCES ON *RT* MODEL LEVELS
C          *OPDEPAD*: AD OF CALCULATION OF OPTICAL DEPTHS
C          *PRFINAD*: AD OF SET-UP OF PROFILE VARIABLES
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
C             ARGUMENTS AND TO INTRODUCE TASKCOMMONS.
C             ALSO, DIRECT CALC REPEATED AT BEGINNING OF AD CODE.
C             ADDED OZONE AND EXTENDED WATER VAPOUR TO CONTROL VECTOR
C          29/6/98 RTTOV5 changes made R. Saunders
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
      INTEGER, INTENT(IN) :: KNPF,KNCHPF
      REAL PEMIS(KNCHPF),PEMIS5(KNCHPF)
      REAL PANGL(KNPF),PANGS(KNPF),PANGA(KNPF),PANGSA(KNPF)
      REAL PAV(NJPLEV,NJPNAV,KNPF),PSAV(NJPNSAV,KNPF)
      REAL PCV(NJPNCV,KNPF),PSSV(NJPNSSV,KNPF)
      REAL PRAD(KNCHPF),PTB(KNCHPF),PPRES(NJPLEV),PGRODY(6,KNPF)
      REAL PAV5(NJPLEV,NJPNAV,KNPF),PSAV5(NJPNSAV,KNPF)
      REAL PCV5(NJPNCV,KNPF),PSSV5(NJPNSSV,KNPF)
      REAL PRAD5(KNCHPF),PTB5(KNCHPF)
      INTEGER KSURF(KNPF),KCHAN(KNCHPF),KPROF(KNCHPF)
      INTEGER IFAIL(KNPF,NJPNSAT)
C
C     -----------------------------------------------------------------
C*         0.   REPEAT DIRECT CALCULATION AND INITIALISE ARRAYS.
C               ------ ------ ----------- --- ---------- ------
      CALL PRFIN(PPRES,PAV5,PSAV5,PSSV5,PCV5,PEMIS5,KNPF,KLENPF,KNAV,
     * KNSAV,KNSSV,KNCV,KNCHPF,PANGL,PANGA,
     * PANGS,PANGSA,PGRODY,KSURF,KSAT,SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,
     * XXM5,XXW5,XXO5,IFAIL)
!      DO 10 J = 1 , KNPF
!       IF(IFAIL(J,KSAT).GE.20)RETURN
! 10   CONTINUE
      CALL OPDEP(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP5,OPDPREF5,SQQ5,SQQA5,
     * SQQO5,XXM5,XXW5,XXO5)
      CALL RTTAU(KPROF,KNCHPF,OPDP5,TAU5,TAUSF5)
      CALL RTINT(KNPF,KCHAN,KPROF,KNCHPF,PRAD5,PTB5,KSAT,
     *PEMIS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *RADCL5,TBCL5)
C
C Initialize AD variables
C
      XXM(:,1:KNPF,:)=0.
      XXW(:,1:KNPF,:)=0.
      XXO(:,1:KNPF,:)=0.
      SQQ(:,1:KNPF)=0.
      SQQA(:,1:KNPF)=0.
      SQQO(:,1:KNPF)=0.
      WMIX(:,1:KNPF)=0.
      OZON(:,1:KNPF)=0.
      TEMP(:,1:KNPF)=0.
      FRACPS(1:KNPF)=0.
      FRACPC(1:KNPF)=0.
      CLDF  (1:KNPF)=0.
      TA    (1:KNPF)=0.
      TS    (1:KNPF)=0.
      B   (1:KNCHPF,:)=0.
      BDT (1:KNCHPF,:)=0.
      BDTR(1:KNCHPF,:)=0.
      TAU (1:KNCHPF,:)=0.
      SURFW(:)=0.
C
C     -----------------------------------------------------------------
C*         4.   INTEGRATE *RT* EQUATION.
C               --------- ---- --------
 400  CONTINUE
      CALL RTINTAD(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,PRAD5,PTB5,KINRAD,
     *KSAT,PEMIS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL,
     *PEMIS5,TAU5,TAUSF5,B5,BA5,BS5,RADOV5,RADO5,BDT5,BDTR5,FCLD5,
     *RADCL5,TBCL5)
C 
C     -----------------------------------------------------------------
C*         3.   CALCULATE TRANSMITTANCES ON *RT* MODEL LEVELS.
C               --------- -------------- -- ---- ----- ------
 300  CONTINUE
      CALL RTTAUAD(KPROF,KNCHPF,OPDP,TAU,TAUSFC,
     *                                OPDP5,TAU5,TAUSF5)
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTHS.
C               --------- ------- ------
 200  CONTINUE
      CALL OPDEPAD(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,SQQA,SQQO,
     * XXM,XXW,XXO,OPDP5,OPDPREF5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)  
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE VARIABLES.
C               --- -- ------- ---------
 100  CONTINUE
 
      CALL PRFINAD(PAV,PSAV,PSSV,PCV,PEMIS,KNPF,KLENPF,KNAV,
     * KNSAV,KNSSV,KNCV,KNCHPF,PANGL,PANGA,
     * PANGS,PANGSA,PGRODY,KSURF,KSAT,SQWVAP,SQOZON,SQQ,SQQA,SQQO,
     * XXM,XXW,XXO,PSAV5,SQWVA5,SQOZO5,
     * SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5) 
C
C     -----------------------------------------------------------------
C
      RETURN
      END
