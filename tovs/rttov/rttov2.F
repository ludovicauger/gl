      SUBROUTINE RTTOV2(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,
     * KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,IFAIL,PRAD,PTB,RADOV,
     * RADO,TAU,TAUSFC)
C
C**** *RTTOV2* - VECTORISED *RT* MODEL 
C                + modifications for cloudy computations
C
C     PURPOSE.
C     --------
C          TO COMPUTE MULTI-CHANNEL RADIANCES AND BRIGHTNESS
C          TEMPERATURES FOR MANY PROFILES.
C
C**   INTERFACE.
C     ----------
C      CALL RTTOV2(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
C            PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHAN,KNCHPF,KPROF,
C            PAV,PSAV,PSSV,PCV,PEMIS,IFAIL,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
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
C          PPRES(KLENPF)  pressure levels (hPa) of atmospheric profile vectors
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
C     
C     Input variables
C          PAV(KLENPF,KNAV,KNPF)         atmospheric profile variables
C          PSAV(KNSAV,KNPF)              surface air variables
C          PSSV(KNSSV,KNPF)              surface skin variables
C          PCV(KNCV,KNPF)           cloud variables (do we keep this option?)
C
C     Input/output variables 
C          PEMIS(KNCHPF)           surface emissivities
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
C     Output variables
C          PRAD(KNCHPF)        radiances (mW/cm-1/ster/sq.m)
C          PTB(KNCHPF)              brightness temperatures (degK)
C          RADOV(KNCHPF,2*KLENPF+2)     overcast radiance at each level in mW/m2/sr/cm-1
!
! Re-dimensioned for cloud computation
! Radov(:,1:KLENPF) : OVERCAST RADIANCES FOR CLOUD AT EACH STD P LEVEL
! Radov(:,KLENPF+1:2*KLENPF) : IDEM FOR DOWNWARD CONTRIBUTION
! Radov(:,2*KLENPF+1) : CLEAR SKY RADIANCE, WITHOUT REFLECTION TERM
! Radov(:,2*KLENPF+2) : REFLECTED CLEAR SKY DOWNWELLING RADIANCE
!
C          RADO(KNCHPF)        overcast radiance at given cloud top in mW/m2/sr/cm-1
C          TAU(KNCHPF,KLENPF) transmittance from each standard pressure level
C          TAUSFC(KNCHPF)      transmittance from surface
C
C     METHOD.
C     -------
C          SEE Saunders et al QJ 1999 (submitted)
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
C           8/7/97 ADDED OZONE AND EXTENDED WATER VAPOUR IN CONTROL VECTOR
C            03/00 RADOV RE-DIMENSIONED FOR CLOUDY COMPUTATIONS
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
#include "cparam.h"
#include "xxtau.h"
#include "optdep.h"
#include "trans.h"
!!#include "rtstor.h"
C
C          /RTSTOR/  STORAGE FOR RT CALCULATION VARIABLES
C               ! FOR VERSION 2, NO LONGER A COMMON
C          13/8/92.
C     COMMON/RTSTOR/B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL
      REAL B(KNCHPF,NJPLEV),BA(KNCHPF),BS(KNCHPF),
     *RADOV(NJPCHPF,2*NJPLEV+2),RADO(NJPCHPF),
     *BDT(KNCHPF,NJPLEV),BDTR(KNCHPF,NJPLEV),FCLD(KNCHPF),
     *RADCL(KNCHPF),TBCL(KNCHPF)
C          B: PLANCK FUNCTIONS FOR TEMPERATURES PROFILES
C             (CHANNELS * PROFILES USED, STD PRESS LEVELS)
C          BA: PLANCK FUNTIONS FOR SURFACE AIR TEMPERATURES
C          BS: PLANCK FUNTIONS FOR SURFACE SKIN TEMPERATURES
C          RADOV: OVERCAST RADIANCES FOR CLOUD AT EACH STD P LEVEL
!
! Re-dimensioned for cloud computation
! Radov(:,1:NJPLEV) : OVERCAST RADIANCES FOR CLOUD AT EACH STD P LEVEL
! Radov(:,NJPLEV+1:2*NJPLEV) : IDEM FOR DOWNWARD CONTRIBUTION
! Radov(:,2*NJPLEV+1) : CLEAR SKY RADIANCE, WITHOUT REFLECTION TERM
! Radov(:,2*NJPLEV+2) : REFLECTED CLEAR SKY DOWNWELLING RADIANCE
!
C          RADO: OVERCAST RADIANCES FOR GIVEN CLOUD-TOP PRESSURES
C          BDT: STORES UPWELLING RADIATION FROM ATMOSPHERE ABOVE EACH
C               LEVEL.
C          BDTR: STORES DOWNWELLING RADIATION AT EACH LEVEL FROM
C                ATMOSPHERE ABOVE
C          FCLD: EFFECTIVE FRACTIONAL CLOUD COVER FOR EACH CHAN * PROF
C          RADCL: CLEAR COLUMN RADIANCES
C          TBCL: CLEAR COLUMN BRIGHTNESS TEMPERATURES IN K
C          *** ALL RADIANCES IN MW/M**2/SR/CM**-1
C
      INTEGER, INTENT(IN) :: KNPF,KNCHPF
      REAL PEMIS(KNCHPF)
      REAL PANGL(KNPF),PANGS(KNPF),PANGA(KNPF),PANGSA(KNPF)
      REAL PAV(NJPLEV,NJPNAV,KNPF),PSAV(NJPNSAV,KNPF)
      REAL PCV(NJPNCV,KNPF),PSSV(NJPNSSV,KNPF)
      REAL PRAD(KNCHPF),PTB(KNCHPF),PPRES(NJPLEV),PGRODY(6,KNPF)

      INTEGER KSURF(KNPF),KCHAN(KNCHPF),KPROF(KNCHPF)
      INTEGER IFAIL(KNPF,NJPNSAT)
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE VARIABLES.
C               --- -- ------- ---------

 100  CONTINUE
      CALL PRFIN(PPRES,PAV,PSAV,PSSV,PCV,PEMIS,KNPF,KLENPF,KNAV,
     * KNSAV,KNSSV,KNCV,KNCHPF,PANGL,PANGA,
     * PANGS,PANGSA,PGRODY,KSURF,KSAT,SQWVAP,SQOZON,SQQ,SQQA,SQQO,
     * XXM,XXW,XXO,IFAIL)
!      DO 110 J = 1 , KNPF
!       IF(IFAIL(J,KSAT).GE.20)RETURN
! 110  CONTINUE
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE OPTICAL DEPTHS.
C               --------- ------- ------
 200  CONTINUE
      CALL OPDEP(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,OPDPREF,SQQ,SQQA,
     * SQQO,XXM,XXW,XXO)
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
      CALL RTINT2(KNPF,KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT,
     *PEMIS,TAU,TAUSFC,B,BA,BS,RADOV,RADO,BDT,BDTR,FCLD,RADCL,TBCL)
C
C     -----------------------------------------------------------------
C
      RETURN
      END



