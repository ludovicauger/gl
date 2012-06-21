SUBROUTINE LAVABOTL(KPROMA,&
 & KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & KVLAG,KWLAG,KTLAG,&
 & LDSLPHY,LD2TLFF1,&
 & PUL9,PVL9,PTL9,PGFLL9,PCL9,&
 & PUL95,PVL95,PTL95,PGFLL95,PCL95,&
 & PUL0,PVL0,PTL0,&
 & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
 & PUL05,PVL05,PTL05,&
 & PURL05,PVRL05,PWRL05,PURL95,PVRL95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & CDLOCK)  

#ifdef DOC
!**** *LAVABOTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                VAlues at the BOundaries: Upper and lower extrapolations.

!     Purpose.
!     --------
!          This subroutine do upper and lower extrapolations of
!          semi-lagrangian quantities for extra-levels JLEV=0
!          and JLEV=KFLEV+1.

!**   Interface.
!     ----------
!        *CALL* *LAVABOTL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - last precomputed level.
!          KFLSA   - first level for dimensioning.
!          KFLEN   - last level for dimensioning.
!          KVLAG   - type of discretization of continuity equation.
!          KWLAG   - type of discretization of momentum equations.
!          KTLAG   - type of discretization of temperature equation.
!          LDSLPHY - .T.: split physics tendencies
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          LDADVO3 - .T. if advection of thermodynamic ozone.

!        INPUT/OUTPUT:
!          PUL9    - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9    - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9    - SL quantity to be interpolated at O for "T" equation.
!          PGFLL9  - SL quantity to be interpolated at O 
!          PCL9    - 3D SL quantity to be interpolated at O for continuity eqn.
! ------------------------ trajectory variables -----------------------
!          PUL95   - SL quantity to be interpolated at O for U-wind eqn.
!          PVL95   - SL quantity to be interpolated at O for V-wind eqn.
!          PTL95   - SL quantity to be interpolated at O for "T" equation.
!          PGFLL95 - SL quantity to be interpolated at O 
!          PCL95   - 3D SL quantity to be interpolated at O for continuity eqn.
! ---------------------------------------------------------------------
!          PUL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL0    - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PURL0   - U-component of the wind used for the
!                    research of the medium and origin points.
!          PVRL0   - V-component of the wind used for the
!                    research of the medium and origin points.
!          PWRL0   - "etadot"-component of the wind used for the
!                    research of the medium and origin points.
!          PURL9   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL9   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
! ------------------------ trajectory variables -----------------------
!          PUL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL05   - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PURL05  - U-component of the wind used for the
!                    research of the medium and origin points.
!          PVRL05  - V-component of the wind used for the
!                    research of the medium and origin points.
!          PWRL05  - "etadot"-component of the wind used for the
!                    research of the medium and origin points.
!          PURL95  - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL95  - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
! ---------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           None
!           Called by LACDYNTL.

!     Reference.
!     ----------
!             Arpege documentation Part I  Chapter 3
!                                  Part II Chapter 5 and 6

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/21
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOM_YGFL , ONLY : YGFL    ,YGFLC

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL95(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PULP9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVLP9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTLP9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLLP9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
! * INPUT-TEST:
INTEGER(KIND=JPIM) :: JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LAVABOTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LAVABOTL') CALL ABOR1('LAVABOTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              NO USE OF TOP AND BOTTOM VALUES COMPUTED IN THE PHYSICS.
!              NORMALLY THESE EXTRAPOLATED VALUES ARE ALWAYS MULTIPLIED
!              BY 0. WE PUT THEM TO 0.
!              --------------------------------------------------------

!        1.1   U,V,T,q,O3,ql,qi,neb and passive scalars.

PURL0(KSTART:KPROF,0)=0.0_JPRB
PVRL0(KSTART:KPROF,0)=0.0_JPRB
PWRL0(KSTART:KPROF,0)=0.0_JPRB
PURL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PVRL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PWRL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PURL05(KSTART:KPROF,0)=0.0_JPRB
PVRL05(KSTART:KPROF,0)=0.0_JPRB
PWRL05(KSTART:KPROF,0)=0.0_JPRB
PURL05(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PVRL05(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PWRL05(KSTART:KPROF,KFLEV+1)=0.0_JPRB
IF (LD2TLFF1) THEN
  PURL9(KSTART:KPROF,0)=0.0_JPRB
  PVRL9(KSTART:KPROF,0)=0.0_JPRB
  PURL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVRL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PURL95(KSTART:KPROF,0)=0.0_JPRB
  PVRL95(KSTART:KPROF,0)=0.0_JPRB
  PURL95(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVRL95(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF
PUL9(KSTART:KPROF,0)=0.0_JPRB
PVL9(KSTART:KPROF,0)=0.0_JPRB
PTL9(KSTART:KPROF,0)=0.0_JPRB
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) PGFLL9(KSTART:KPROF,0,YGFLC(JGFL)%MP_SL1)=0.0_JPRB
ENDDO
PUL95(KSTART:KPROF,0)=0.0_JPRB
PVL95(KSTART:KPROF,0)=0.0_JPRB
PTL95(KSTART:KPROF,0)=0.0_JPRB
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) PGFLL95(KSTART:KPROF,0,YGFLC(JGFL)%MP_SL1)=0.0_JPRB
ENDDO

IF (KWLAG /= 2) THEN
  PUL0(KSTART:KPROF,0)=0.0_JPRB
  PVL0(KSTART:KPROF,0)=0.0_JPRB
  PUL05(KSTART:KPROF,0)=0.0_JPRB
  PVL05(KSTART:KPROF,0)=0.0_JPRB
ENDIF
IF (KTLAG /= 2) THEN
  PTL0(KSTART:KPROF,0)=0.0_JPRB
  PTL05(KSTART:KPROF,0)=0.0_JPRB
ENDIF
PUL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PVL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PTL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) PGFLL9(KSTART:KPROF,KFLEV+1,YGFLC(JGFL)%MP_SL1)=0.0_JPRB
ENDDO
PUL95(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PVL95(KSTART:KPROF,KFLEV+1)=0.0_JPRB
PTL95(KSTART:KPROF,KFLEV+1)=0.0_JPRB
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) PGFLL95(KSTART:KPROF,KFLEV+1,YGFLC(JGFL)%MP_SL1)=0.0_JPRB
ENDDO

IF (KWLAG /= 2) THEN
  PUL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PUL05(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVL05(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF
IF (KTLAG /= 2) THEN
  PTL0(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PTL05(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF

IF( LDSLPHY ) THEN   !!! T/L NOT YET CODED !!!
  PULP9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PVLP9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PTLP9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFLLP9(KSTART:KPROF,KFLEV+1,JGFL)=0.0_JPRB
    ENDIF
  ENDDO
ENDIF

!        1.2   Continuity equation terms.

IF (KVLAG == 2.OR.KVLAG == 3) THEN
  PCL9(KSTART:KPROF,0)=0.0_JPRB
  PCL9(KSTART:KPROF,KFLEV+1)=0.0_JPRB
  PCL95(KSTART:KPROF,0)=0.0_JPRB
  PCL95(KSTART:KPROF,KFLEV+1)=0.0_JPRB
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAVABOTL',1,ZHOOK_HANDLE)
END SUBROUTINE LAVABOTL

