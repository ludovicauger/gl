SUBROUTINE OPK(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_PVAZIN,YD_PVAZOUT,YDVARBC)

!**** *OPK* - Computes resultant control vector for linear operator

!     Purpose.
!     --------
!           For input vector gives the result of tangent linear,adjoint,
!        or combination of these operators acting on the input vector.

!**   Interface.
!     ----------
!        *CALL* *OPK(YD_PVAZIN,YD_PVAZOUT)

!        Explicit arguments :
!        --------------------
!        YD_PVAZIN : input variable  (DO NOT MODIFY in the sub)
!        YD_PVAZOUT: output variable

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!      Joseph Tribbia & Roberto Buizza    *ECMWF*
!      Original : 92-02-25

!     Modifications.
!     --------------
!      Mike Fisher    : 01-05-15 Hankel Singular vectors (NLANTYPE=10,11)
!      Y. Tremolet    : 02-08-08 use control_vectors
!      Claude Fischer : 02-09-11 merge Aladin LAM with global IFS version
!                                (only for nlantype=1 )
!      Mike Fisher    : 03-03-19 Stochastic Optimals, EOFs and balanced truncation
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M Leutbecher  12-May-2004 subspace singular vectors
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      M.Fisher 15-Feb-2013 SCALP_SRUCT
!      K. Yessad (July 2014): Move some variables.
!      A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!      O. Marsden   August 2016  Removed use of SPA3

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, LOBS, LELAM, LOBSC1, LOBSREF, LSIMOB, NCNTVAR  
USE YOMRIP   , ONLY : YRRIP
USE YOMCT1   , ONLY : N1HIS
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMVAR   , ONLY : NSIM4D
USE YOMLCZ   , ONLY : NLANCOUNT,NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,&
 & NWTRMIN1 ,NWTRMAX1 ,LANCZOS  ,LOCNORM  ,LSPTRLC0 ,&
 & LSPTRLC1 ,LNEWNORMT0,LFORCE  ,LFORCEWR, L_UNPREDICTABLE_COMPONENTS ,&
 & L_SOS, L_EOFS, TSTEP_STATE_4D,&
 & L_SUBSPACE_SVS,N_DIM_SUBSPACE, YV_SUBSPACE
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP
USE YOMCT3   , ONLY : NSTEP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE ELBC0A_MOD,ONLY : NECRIPL  ,NECOTL   ,NECOAD
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE YOMSPJB , ONLY : BACKGROUND
USE YOMTRAJ , ONLY : TRAJEC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to OPM
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PVAZIN
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVAZOUT
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC

!     ------------------------------------------------------------------
TYPE(CONTROL_VECTOR) :: YL_ZWEIGHTS, YL_ZZERO
TYPE(CONTROL_VECTOR) :: YL_ZVAZX, YL_ZVAZG, YL_ZVAZY, YL_ZVAZH

INTEGER(KIND=JPIM) :: ILANTYPE, ITYPE, IDUM, JS

REAL(KIND=JPRB) ::  ZNORMV0, ZNORMV0LAN, ZNORMV1, ZNORMV2,&
 & ZNORMV3, ZNORMV4, ZNORMV5, ZNORMV6, ZNORMV6LAN,&
 & ZNORMV7, ZTHETA1, ZTHETA2, ZTHETA3, ZTHETA4,&
 & ZALPHA,ZNORMV8,ZNORMV9,ZNORMV10
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "cainad.intfb.h"
#include "cainin.intfb.h"
#include "caininad.intfb.h"
#include "chavar.intfb.h"
#include "chavarad.intfb.h"
#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "chnorm.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
#include "cvaru2i.intfb.h"
#include "cvaru2iad.intfb.h"
#include "echnorm.intfb.h"
#include "eof_matrix.intfb.h"
#include "esptrlcz.intfb.h"
#include "lcnorad.intfb.h"
#include "lcnortl.intfb.h"
#include "lcztoifs.intfb.h"
#include "opm.intfb.h"
#include "scaas.intfb.h"
#include "sptrlcz.intfb.h"
#include "su2yom.intfb.h"
#include "suscal.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OPK',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP)
!     ------------------------------------------------------------------

!*    0. Variable initialization

ZNORMV0LAN=9999._JPRB
ZNORMV0=9999._JPRB
ZNORMV1=9999._JPRB
ZNORMV7=9999._JPRB
ZNORMV2=9999._JPRB
ZNORMV3=9999._JPRB
ZNORMV4=9999._JPRB
ZNORMV5=9999._JPRB
ZNORMV6=9999._JPRB
ZNORMV6LAN=9999._JPRB
ZNORMV8=9999._JPRB
ZNORMV9=9999._JPRB
ZNORMV10=9999._JPRB
ZTHETA1=9999._JPRB
ZTHETA2=9999._JPRB
ZTHETA3=9999._JPRB
ZTHETA4=9999._JPRB
!     ------------------------------------------------------------------

!*    1. Define the OPK operator for the Lanczos algorithm
!     ----------------------------------------------

IDUM=-999

!     In case where no specific treatment of the lateral boundaries
!     is foreseen, either in TL or AD model,
!     force coupling at t0 (coupling at t+dt is then inconsistent)

IF (LELAM.AND.(NECOTL == 0.OR.NECOAD == 0)) THEN
  NECRIPL=0
ENDIF

!     Update Lanczos counter

NLANCOUNT=NLANCOUNT+1
WRITE(NULOUT,'('' >> Sub OPK << '')')
WRITE(NULOUT,'('' - Lan counter= '',I5,'' - Int type= '',&
 & I2)') NLANCOUNT,NLANTYPE  

IF (.NOT.L_EOFS) THEN
  CALL ALLOCATE_CTLVEC(YL_ZVAZX)
  CALL ALLOCATE_CTLVEC(YL_ZVAZG)
ENDIF

!     ------------------------------------------------------------------
IF (L_EOFS) THEN

!     EOF MATRIX  (integral over time of M M*)

  CALL EOF_MATRIX(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_PVAZIN,YD_PVAZOUT,YDVARBC)

ELSEIF (NLANTYPE==1 .OR. NLANTYPE==10 .OR. NLANTYPE==11) THEN
!     ------------------------------------------------------------------

!     NLANTYPE=1: linear and adjoint integration with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation
!     NLANTYPE=10: singular vectors of M^2 (pseudo-Hankel singular vectors)
!     NLANTYPE=11: pseudo-Hankel balancing transformation vectors

!     Solve the eigenvalue problem of the operator:
!     E(-1/2).CN0*.S0*.L*.T*.S1*.E.S1.T.L.S0.CN0.E(-1/2)=
!     = E(1/2).E(-1).CN0*.S0*.L*.T*.S1*.E.S1.T.L.S0.CN0.E(-1/2)

!     - coordinate transformation from variables normalized with respect
!       to the canonical Euclidean product (as in the Lanczos code), to
!       variables normalized with respect to the SCALP norm ( as in IFS)
!       [ E(-1/2) ]
!     - canonical injection
!     - re-definition of norm at t0 [ CN0 ]
!     - spectral truncation [ S0 ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inv of canonical inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of spectral truncation [ S0* ]
!     - adj of re-definition of norm at t0 [ CN0* ]
!     - adj of can inj [ E(-1) ]
!     - inverse of coord transformation [ E(1/2) ]

!     - norm control

  ZNORMV0LAN=DOT_PRODUCT(YD_PVAZIN,YD_PVAZIN)

!     - project into subspace
  YL_ZVAZX=YD_PVAZIN
  IF (L_SUBSPACE_SVS) THEN
    WRITE(NULOUT,*) 'OPK: projection in subspace; JS, ZALPHA '
    DO JS=1, N_DIM_SUBSPACE
      ZALPHA=DOT_PRODUCT(YD_PVAZIN,YV_SUBSPACE(JS))
      YL_ZVAZX%DATA = YL_ZVAZX%DATA - ZALPHA * YV_SUBSPACE(JS)%DATA
      WRITE(NULOUT,'(I3,X,E12.4)') JS, ZALPHA
    ENDDO
    ZNORMV8=DOT_PRODUCT(YL_ZVAZX,YL_ZVAZX)
  ENDIF
!     - from pseudo-variables to IFS-variables in complex space

  YL_ZVAZX%DATA =YL_ZVAZX%DATA  * SCALP_STRUCT%YRSCALPSQRT%DATA 

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZX,YL_ZVAZX,ZNORMV0)

!     - canonical inject

  CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)

!     - re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    IF (.NOT.LELAM) THEN
      CALL CHNORM(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YL_ZVAZG,YDVARBC)
    ELSE
      CALL ECHNORM(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YL_ZVAZG,YDVARBC)
    ENDIF
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV7)
  ENDIF

!     - tendency forcing

  IF (LFORCE) THEN
    LFORCEWR=.TRUE.
    CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    LFORCEWR=.FALSE.
    CALL ALLOCATE_CTLVEC(YL_ZZERO)
    YL_ZZERO=0.0_JPRB
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZZERO,YDVARBC)
    CALL DEALLOCATE_CTLVEC(YL_ZZERO)
  ENDIF

!     - sqrt(background covariance)

  IF (L_UNPREDICTABLE_COMPONENTS) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    NCNTVAR=2
    JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
    CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YL_ZVAZG,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
  ENDIF

!     - linear integration (adjoint if calculating EOFs)

  N1HIS=0
  CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  N1HIS=1

!     - inverse(sqrt(background covariance))

  IF (L_UNPREDICTABLE_COMPONENTS) THEN
    NCNTVAR=2
    JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
    CALL CHAVAR(YDGEOMETRY,YDFIELDS,YDGMV5,YL_ZVAZG,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

  IF (NLANTYPE==10 .OR. NLANTYPE==11) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    WHERE (SCALP_STRUCT%YSCALPSQRT%DATA(:)==0.0_JPRB) YL_ZVAZX%DATA(:)=0.0_JPRB
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  ENDIF
  N1HIS=1

!     - norm control

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - norm control

    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV5)


!     - Trapezoidal rule integration gives weight 0.5 to end points

  IF (L_SOS) THEN
    YL_ZVAZG%DATA(:) = 0.5*YL_ZVAZG%DATA(:)
  ENDIF

!     - adj of inverse of canonical injection

  CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    ELSE
      CALL ESPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    ENDIF
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - adj inverse(sqrt(background covariance))

  IF (L_UNPREDICTABLE_COMPONENTS) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    NCNTVAR=2
    JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
    CALL CHAVARAD(YDGEOMETRY,YDFIELDS,YDGMV5,YL_ZVAZX,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
  ENDIF

!     - adj of linear integration (linear integration if calculating EOFs)

  N1HIS=0
  CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  N1HIS=1

!     - adj sqrt(background covariance)

  IF (L_UNPREDICTABLE_COMPONENTS) THEN
    YL_ZVAZX=0.0_JPRB
    NCNTVAR=2
    JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
    CALL CHAVARINAD(YDGEOMETRY,YDMTRAJ,YDFIELDS,YL_ZVAZX,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
  ENDIF

  IF (NLANTYPE==10 .OR. NLANTYPE==11) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    WHERE (SCALP_STRUCT%YSCALPSQRT%DATA(:)==0.0_JPRB) YL_ZVAZG%DATA(:)=0.0_JPRB
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  ENDIF
  N1HIS=1

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    IF (.NOT.LELAM) THEN
      CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    ELSE
      CALL ESPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    ENDIF
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    IF (.NOT.LELAM) THEN
      CALL CHNORM(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YL_ZVAZG,YDVARBC)
    ELSE
      CALL ECHNORM(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YL_ZVAZG,YDVARBC)
    ENDIF
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of canonical injection

  YL_ZVAZG=0.0_JPRB
  CALL CAINAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

  YD_PVAZOUT%DATA = YL_ZVAZG%DATA * SCALP_STRUCT%YSCALPSQRT%DATA


!     - (adjoint of ) project into subspace
  ZNORMV9=DOT_PRODUCT(YD_PVAZOUT,YD_PVAZOUT)
  IF (L_SUBSPACE_SVS) THEN
    YL_ZVAZX=YD_PVAZOUT
    WRITE(NULOUT,*) 'OPK: (adj) projection in subspace; JS, ZALPHA '
    DO JS=1, N_DIM_SUBSPACE
      ZALPHA=DOT_PRODUCT(YD_PVAZOUT,YV_SUBSPACE(JS))
      YL_ZVAZX%DATA = YL_ZVAZX%DATA - ZALPHA * YV_SUBSPACE(JS)%DATA
      WRITE(NULOUT,'(I3,X,E12.4)') JS, ZALPHA
    ENDDO
    YD_PVAZOUT=YL_ZVAZX
    ZNORMV10=DOT_PRODUCT(YD_PVAZOUT,YD_PVAZOUT)
  ENDIF

!     - Trapezoidal rule integration. Add end point and multiply by dt

  IF (L_SOS) THEN
    YL_ZVAZX%DATA =YD_PVAZIN%DATA  * SCALP_STRUCT%YRSCALPSQRT%DATA 
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    IF (LOCNORM) CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    YL_ZVAZG%DATA = 0.5 * YL_ZVAZG%DATA
    CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    IF (LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    CALL CAINAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    YL_ZVAZX%DATA =YD_PVAZIN%DATA  * SCALP_STRUCT%YSCALPSQRT%DATA
    YD_PVAZOUT%DATA = TSTEP_STATE_4D*(YD_PVAZOUT%DATA + 0.5*YL_ZVAZG%DATA(:))
  ENDIF

!     - norm control

  ZNORMV6LAN=DOT_PRODUCT(YD_PVAZOUT,YD_PVAZOUT)

!     - output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0lan: input vector (pseudo vars.)'')')
  WRITE(NULOUT,'('' V8: input vector projected into subspace (ifs vars.)'')')
  WRITE(NULOUT,'('' V0: input vector    (ifs vars.)'')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector (ifs vars.)'')')
  WRITE(NULOUT,'('' V9: output vector (pseudo vars.)'')')
  WRITE(NULOUT,'('' V10:proj.output vector (pseudo vars.)'')')
  WRITE(NULOUT,'('' V6lan:   output vector (pseudo vars.)'')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V8|2= '',E26.20)') ZNORMV8
  WRITE(NULOUT,'(''     |V0|2= '',E26.20)') ZNORMV0
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2= '',E26.20)') ZNORMV6
  WRITE(NULOUT,'(''     |V9|2= '',E26.20)') ZNORMV9
  WRITE(NULOUT,'(''    |V10|2= '',E26.20)') ZNORMV10
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 2) THEN
!     ------------------------------------------------------------------

!     - NLANTYPE=2: linear and adjoint integration with covariance matrix
!                   constraint with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     R(-1/2).V*.S0*.L*.T*.S1*.E.S1.T.L.S0.V.R(-1/2)

!     - coord trans from real to complex [ R(-1/2) ]
!     - canonical injection
!     - spectral truncation [ S0 ]
!     - coordinate transformation using covariance matrix [ V ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inverse of can inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of coordinate transformation [ V* ]
!     - adj of spectral truncation [ S0* ]
!     - inverse of canonical injection
!     - adj of coord trans from real to complex [ R(-1/2) ]

!     - norm control

  ZNORMV0LAN=DOT_PRODUCT(YD_PVAZIN,YD_PVAZIN)

!     - coord tranf from real to complex

  ITYPE=1
  CALL LCZTOIFS(YDGEOMETRY,ITYPE,YD_PVAZIN,YL_ZVAZX)

!     - canonical inject

  CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

! CALL ABOR1('OPK: ALL THESE CALLS TO CVARU3.. BROKEN/MH')
!!  CALL CVARU3I
  CALL CVARU2I(YDGEOMETRY,JB_STRUCT)

!     - norm control

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
  CALL SCAAS(IDUM,YL_ZVAZX,YL_ZVAZX,ZNORMV1)

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV7)
  ENDIF

!     - linear integration

  N1HIS=0
  CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  N1HIS=1

!     - norm control

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
  CALL SCAAS(IDUM,YL_ZVAZX,YL_ZVAZX,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - norm control

    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV5)

!     - adj of canonical injection

  CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - adj of linear integration

  N1HIS=0
  CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  N1HIS=1

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of coordinate transf

  CALL CVARU2IAD(YDGEOMETRY,JB_STRUCT)
!  CALL CVARU3IAD

!     - inv of canonical injection

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)

!     - adj of coord tranf from real to complex

  ITYPE=1
  CALL LCZTOIFS(YDGEOMETRY,ITYPE,YL_ZVAZX,YD_PVAZOUT)

!     - norm control

  ZNORMV6LAN=DOT_PRODUCT(YD_PVAZOUT,YD_PVAZOUT)

!     - Output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V1: vector after coord transf'')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL '')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V1|2= '',E26.20)') ZNORMV1
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 3) THEN
!     ------------------------------------------------------------------

!     - NLANTYPE=3: covariance matrix eigenvectors with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     R(-1/2).V*.S0*.T*.S1*.E.S1.T.S0.V.R(-1/2)

!     - coord transf from real to complex [ R(-1/2) ]
!     - canonical injection
!     - coordinate transformation [ V ]
!     - spectr trunc [ S0 ]
!     - gg localization [ T ]
!     - spectr trunc [ S1 ]
!     - inverse of can inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectr trunc [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of spectr trunc [ S0* ]
!     - adj of coordinate transformation [ V* ]
!     - inverse of can inj
!     - adj of coord transf from real to complex [ R(-1/2) ]

!     - norm control

  ZNORMV0LAN=DOT_PRODUCT(YD_PVAZIN,YD_PVAZIN)

!     - coord tranf from real to complex

  ITYPE=1
  CALL LCZTOIFS(YDGEOMETRY,ITYPE,YD_PVAZIN,YL_ZVAZX)

!     - canonical inject

  CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)

!     - coordinate transformation form the variables defined in the space
!       where the pdf is isotropic, to model variables

! CALL ABOR1('OPK: ALL THESE CALLS TO CVARU3.. BROKEN/MH')
!  CALL CVARU3I
  CALL CVARU2I(YDGEOMETRY,JB_STRUCT)

!     - norm control

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
  CALL SCAAS(IDUM,YL_ZVAZX,YL_ZVAZX,ZNORMV1)

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV7)
  ENDIF

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - norm control

    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV5)

!     - adj of canonical injection

  CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of coordinate transf

  CALL CVARU2IAD(YDGEOMETRY,JB_STRUCT)
! CALL ABOR1('OPK: ALL THESE CALLS TO CVARU3.. BROKEN/MH')
!  CALL CVARU3IAD

!     - inv of canonical injection

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)

!     - adj of coord tranf from real to complex

  ITYPE=1
  CALL LCZTOIFS(YDGEOMETRY,ITYPE,YL_ZVAZX,YD_PVAZOUT)

!     - norm control

  ZNORMV6LAN=DOT_PRODUCT(YD_PVAZOUT,YD_PVAZOUT)

!     - Output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V1: vector after coord trans'')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V1|2= '',E26.20)') ZNORMV1
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 4) THEN
!     ------------------------------------------------------------------

!     NLANTYPE=4: adaption of nlantype=1 to run in NCONF=131
!                 - linear and adjoint integration with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     E(-1/2).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)=
!     = E(1/2).E(-1).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)

!     - coordinate transformation from variables normalized with respect
!       to the canonical Euclidean product (as in the Lanczos code), to
!       variables normalized with respect to the SCALP norm ( as in IFS)
!       [ E(-1/2) ]
!     - canonical injection
!     - spectral truncation [ S0 ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inv of canonical inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of spectral truncation [ S0* ]
!     - adj of can inj [ E(-1) ]
!     - inverse of coord transformation [ E(1/2) ]

!     - norm control

! setting in 601

  L131TL=.FALSE.
  LOBSTL=.FALSE.
  LSIMOB=.TRUE.
  LOBS=.FALSE.

! needed for nstar2 & nstop2 & nstp

  CALL SU2YOM

  WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',&
   & NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2  

  NCONF=601
  CALL SUSCAL(YDGEOMETRY,YDFIELDS,YDMTRAJ,SCALP_STRUCT,YDVARBC,JB_STRUCT)

!----------------------------------------------------

  ZNORMV0LAN=DOT_PRODUCT(YD_PVAZIN,YD_PVAZIN)

!     - from pseudo-variables to IFS-variables in complex space

  YL_ZVAZX%DATA = YD_PVAZIN%DATA * SCALP_STRUCT%YRSCALPSQRT%DATA

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZX,YL_ZVAZX,ZNORMV0)

!     - canonical inject

  CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)

!     - re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    CALL CHNORM(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YL_ZVAZG,YDVARBC)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV7)
  ENDIF

!     - linear integration

  N1HIS=0
  CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  N1HIS=1

!     - norm control

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV2)

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - norm control

    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV3)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

    CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV4)
  ENDIF

!     - inv of canonical inj

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV5)

!     - adj of inverse of canonical injection

  CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - adj of linear integration

  N1HIS=0
  CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  N1HIS=1

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of re-definition of norm at t0 

  IF (LNEWNORMT0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    CALL CHNORM(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YL_ZVAZG,YDVARBC)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of canonical injection

  YL_ZVAZG=0.0_JPRB
  CALL CAINAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)

!     - norm control

  CALL SCAAS(IDUM,YL_ZVAZG,YL_ZVAZG,ZNORMV6)

!     - from IFS-variables to pseudo-variables

  YD_PVAZOUT%DATA=YL_ZVAZG%DATA*SCALP_STRUCT%YSCALPSQRT%DATA

!     - norm control

  ZNORMV6LAN=DOT_PRODUCT(YD_PVAZOUT,YD_PVAZOUT)

!     - output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZ (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZ (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V0|2= '',E26.20)') ZNORMV0
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V5|2= '',E26.20)') ZNORMV5
  WRITE(NULOUT,'(''     |V6|2= '',E26.20)') ZNORMV6
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
ELSEIF ( (NLANTYPE == 5).OR.(NLANTYPE == 6).OR.(&
   & NLANTYPE == 8).OR.(NLANTYPE == 9)     ) THEN  
!     ------------------------------------------------------------------

!     NLANTYPE=5/6/8/9: adaption of nlantype=1 to run in control space
!                    nlantype=5:  OPM is identity
!                    nlantype=6:  OPM is Hessian
!                    -linear and adjoint integration with
!                    - local projection operator
!                    - initial spectral truncation
!                    - final spectral truncation

!     Solve the eigenvalue problem of the operator:
!     E(-1/2).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)=
!     = E(1/2).E(-1).S0*.L*.T*.S1*.E.S1.T.L.S0.E(-1/2)

!     - coordinate transformation from variables normalized with respect
!       to the canonical Euclidean product (as in the Lanczos code), to
!       variables normalized with respect to the SCALP norm ( as in IFS)
!       [ E(-1/2) ]
!     - canonical injection
!     - spectral truncation [ S0 ]
!     - linear integration [ L ]
!     - gg localization [ T ]
!     - spectral truncation [ S1 ]
!     - inv of canonical inj
!     - adjoint of the inverse of the canonical injection [ E ]
!     - adj of spectral truncation [ S1* ]
!     - adj of gg localization [ T* ]
!     - adj of linear integration [ L* ]
!     - adj of spectral truncation [ S0* ]
!     - adj of can inj [ E(-1) ]
!     - inverse of coord transformation [ E(1/2) ]

  WRITE(NULOUT,*) 'VARIATIONAL LOGICALS BEFORE OPK'

  WRITE(NULOUT,'('' L131TL='',L1)') L131TL
  WRITE(NULOUT,'('' LOBSTL='',L1)') LOBSTL
  WRITE(NULOUT,'('' LSIMOB='',L1)') LSIMOB
  WRITE(NULOUT,'('' LOBSREF='',L1)') LOBSREF
  WRITE(NULOUT,'('' LOBSC1='',L1)') LOBSC1
  WRITE(NULOUT,'('' LOBS='',L1)') LOBS

  CALL ALLOCATE_CTLVEC(YL_ZVAZY)
  CALL ALLOCATE_CTLVEC(YL_ZVAZH)
  CALL ALLOCATE_CTLVEC(YL_ZWEIGHTS)

! setting in 601

  L131TL=.FALSE.
  LOBSTL=.FALSE.
  LSIMOB=.TRUE.
  LOBS=.FALSE.

! copy the energy inner product weights into ZWEIGHTS

  NCONF=601
  CALL SUSCAL(YDGEOMETRY,YDFIELDS,YDMTRAJ,SCALP_STRUCT,YDVARBC,JB_STRUCT)
  YL_ZWEIGHTS = SCALP_STRUCT%YSCALP

! reset SCALP to the spectral inner product

  NCONF=131
  CALL SUSCAL(YDGEOMETRY,YDFIELDS,YDMTRAJ,SCALP_STRUCT,YDVARBC,JB_STRUCT)

! needed for nstar2 & nstop2 & nstp

  CALL SU2YOM

  WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',&
   & NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2  

!     - norm control

  ZNORMV0LAN = DOT_PRODUCT(YD_PVAZIN,YD_PVAZIN)

! from Euclidean inner product to spectral inner product

  YL_ZVAZX%DATA = YD_PVAZIN%DATA * SCALP_STRUCT%YRSCALPSQRT%DATA

  ZNORMV0 = DOT_PRODUCT(YL_ZVAZX,YL_ZVAZX,YL_ZWEIGHTS)

! from control to model variables

  JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
  YL_ZVAZY = YL_ZVAZX
  CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YL_ZVAZY,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
  JB_STRUCT%JB_DATA%LSUBBG=.TRUE.

!     - zero specific humidity

  YDFIELDS%YRSPEC%Q(:,:) = 0.0_JPRB  !! was SPA3

!     - spectral truncation

  IF (LSPTRLC0) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    ZNORMV7 = DOT_PRODUCT(YL_ZVAZG,YL_ZVAZG,YL_ZWEIGHTS)
  ENDIF

!     - extra projection

!     - linear integration

  N1HIS=0
  NCONF=601
  CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  NCONF=131
  N1HIS=1

  CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ZNORMV2 = DOT_PRODUCT(YL_ZVAZG,YL_ZVAZG,YL_ZWEIGHTS)

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) THEN
    CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    ZNORMV3 = DOT_PRODUCT(YL_ZVAZG,YL_ZVAZG,YL_ZWEIGHTS)
  ENDIF

!     - spectral truncation

  IF (LSPTRLC1) THEN
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAIN(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
    ZNORMV4 = DOT_PRODUCT(YL_ZVAZG,YL_ZVAZG,YL_ZWEIGHTS)
  ENDIF

!     - inv of canonical inj

!     - adj of inverse of canonical injection

  IF(NLANTYPE == 8.OR. NLANTYPE == 9) THEN
    JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
    YDFIELDS%YRSPEC%Q(:,:) = 0.0_JPRB  !! was SPA3
    CALL CHAVAR(YDGEOMETRY,YDFIELDS,YDGMV5,YL_ZVAZH,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
    CALL CHAVARAD(YDGEOMETRY,YDFIELDS,YDGMV5,YL_ZVAZH,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
    YDFIELDS%YRSPEC%Q(:,:) = 0.0_JPRB  !! was SPA3
    JB_STRUCT%JB_DATA%LSUBBG=.TRUE.
  ELSE
    CALL CAININ(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG%DATA=YL_ZVAZX%DATA*YL_ZWEIGHTS%DATA*SCALP_STRUCT%YRSCALP%DATA
    CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of spectral truncation

  IF(LSPTRLC1) THEN
    CALL CAINAD(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN1,NWTRMAX1)
    CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!     - adj of linear integration

  N1HIS=0
  NCONF=601
  CALL CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
  NCONF=131
  N1HIS=1

!     - adjoint of extra projection

!     - adj of spectral truncation

  IF(LSPTRLC0) THEN
    CALL CAINAD(YDGEOMETRY,YDFIELDS,YL_ZVAZX,YDVARBC)
    YL_ZVAZG=YL_ZVAZX
    CALL SPTRLCZ(YDGEOMETRY,YL_ZVAZG,NWTRMIN0,NWTRMAX0)
    CALL CAININAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ENDIF

!     - zero specific humidity

  YDFIELDS%YRSPEC%Q(:,:) = 0.0_JPRB  !! was SPA3

  YL_ZVAZG=0.0_JPRB
  CALL CAINAD(YDGEOMETRY,YDFIELDS,YL_ZVAZG,YDVARBC)
  ZNORMV6 = DOT_PRODUCT(YL_ZVAZG,YL_ZVAZG,YL_ZWEIGHTS)

  JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
  YL_ZVAZH = 0.0_JPRB
  CALL CHAVARINAD(YDGEOMETRY,YDMTRAJ,YDFIELDS,YL_ZVAZH,BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
  YD_PVAZOUT = YL_ZVAZH
  JB_STRUCT%JB_DATA%LSUBBG=.TRUE.

! reset some variational logicals to 131 setting

  L131TL=.TRUE.
  LOBSTL=.TRUE.
  LSIMOB=.FALSE.
  LOBS=.TRUE.

! back to Euclidean inner product space

  YD_PVAZOUT%DATA = YD_PVAZOUT%DATA * SCALP_STRUCT%YSCALPSQRT%DATA
  ZNORMV6LAN = DOT_PRODUCT (YD_PVAZOUT,YD_PVAZOUT)

  CALL DEALLOCATE_CTLVEC(YL_ZVAZY)
  CALL DEALLOCATE_CTLVEC(YL_ZVAZH)
  CALL DEALLOCATE_CTLVEC(YL_ZWEIGHTS)

!     - output the norm control

  WRITE(NULOUT,'('' >> Sub OPK <<'')')
  WRITE(NULOUT,'('' Norm2 V Lanczos: |V|2lan=<V;V> '')')
  WRITE(NULOUT,'('' Norm2 V: |V|2=<V;SCALP*V> '')')
!     WRITE(NULOUT,'('' Angle THETA between V1 and V2: '')')
!     WRITE(NULOUT,'(''   THETA=ACOS( <V1;SCALP*V2>/(|V1|*|V2|) )'')')
  WRITE(NULOUT,'('' V0: input vector '')')
  WRITE(NULOUT,'('' V7: vector after SPTRLCZTL (t=0) '')')
  WRITE(NULOUT,'('' V2: vector after CNT3TL'')')
  WRITE(NULOUT,'('' V3: vector after LOCNORTL '')')
  WRITE(NULOUT,'('' V4: vector after SPTRLCZTL (t=end) '')')
  WRITE(NULOUT,'('' V5: vector before adj int '')')
  WRITE(NULOUT,'('' V6: output vector '')')
!     WRITE(NULOUT,'('' THETA1: angle between V1 and V0 '')')
!     WRITE(NULOUT,'('' THETA2: angle between V2 and V0 '')')
!     WRITE(NULOUT,'('' THETA3: angle between V3 and V0 '')')
!     WRITE(NULOUT,'('' THETA4: angle between V3 and V1 '')')
  WRITE(NULOUT,'(''     |V0|2lan= '',E26.20)') ZNORMV0LAN
  WRITE(NULOUT,'(''     |V0|2= '',E26.20)') ZNORMV0
  WRITE(NULOUT,'(''     |V7|2= '',E26.20)') ZNORMV7
  WRITE(NULOUT,'(''     |V2|2= '',E26.20)') ZNORMV2
  WRITE(NULOUT,'(''     |V3|2= '',E26.20)') ZNORMV3
  WRITE(NULOUT,'(''     |V4|2= '',E26.20)') ZNORMV4
  WRITE(NULOUT,'(''     |V6|2= '',E26.20)') ZNORMV6
  WRITE(NULOUT,'(''     |V6|2lan= '',E26.20)') ZNORMV6LAN
!     WRITE(NULOUT,'(''         THETA1= '',E26.20)') ZTHETA1
!     WRITE(NULOUT,'(''         THETA2= '',E26.20)') ZTHETA2
!     WRITE(NULOUT,'(''         THETA3= '',E26.20)') ZTHETA3
!     WRITE(NULOUT,'(''         THETA4= '',E26.20)') ZTHETA4

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
ELSEIF(NLANTYPE == 7) THEN
!     ------------------------------------------------------------------

!  copy of opm(NLANTYPE=6): Hessian of 3D-Var 

  ILANTYPE=NLANTYPE
  NLANTYPE=6

  CALL OPM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_PVAZIN,YD_PVAZOUT,YDVARBC)

  NLANTYPE=ILANTYPE

ENDIF

IF (.NOT.L_EOFS) THEN
  CALL DEALLOCATE_CTLVEC(YL_ZVAZX)
  CALL DEALLOCATE_CTLVEC(YL_ZVAZG)
ENDIF

!     ------------------------------------------------------------------
NSIM4D=NSIM4D+1
!     -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('OPK',1,ZHOOK_HANDLE)
END SUBROUTINE OPK
!     -------------------------------------------------------------------

