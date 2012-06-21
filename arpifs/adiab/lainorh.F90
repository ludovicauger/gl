SUBROUTINE LAINORH( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KSVDLAG,LDQMVD,LDQMHVD,LDSPLINEVD,&
 & PVWVL9,PVWVL0,&
 & KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH,PVINTDSH,&
 ! --- OUTPUT --------------------------------------------------------
 & PVWV9,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LAINORH - semi-LAgrangian scheme:(Interpolation)
!               INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      This subroutine calls a subroutine that performs interpolations
!      at the origin point of the SL trajectory.
!      LAINORH is a version of LAINOR for half-levels quantities.

!**   Interface.
!     ----------
!        *CALL* *LAINORH(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1      - horizontal dimension of SLBUF1.
!          KPROMA      - horizontal dimension.
!          KSTART      - first elt of arrays where computations are performed.
!          KPROF       - depth of work.
!          KFLEV       - vertical dimension.
!          KFLDN       - number of the first field for semi-lag variables.
!          KFLDX       - number of the last field for semi-lag variables.
!          KSVDLAG     - type of interpolations in the RHS of "vwv" equation.
!          LDQM[X]     - Use three-dimensional quasi-monotone interpolation
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDQMH[X]    - Use quasi-monotone interpolation in the horizontal
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDSPLINEVD  - Use three-dimensional spline interpolation for
!                        the vertical divergence (NH) field.
!          PVWVL9      - 3D quantity to interpolate at O in "gw" equation.
!          PVWVL0      - Second quantity to interpolate at O in "gw" eqn.
!                        if KSVDLAG=3.
!          KL0H        - index of the four western points
!                        of the 16 points interpolation grid.
!          PDLOH       - weights (distances) for horizontal interpolation
!                        on a same longitude.
!          PDLATH      - weight (distance) for horizontal interpolation
!                        on a same latitude.
!          PCLAH       - weights (distances) for horizontal cubic interpolation
!                        on a same latitude.
!          PDVERH      - weights (distances) for vertical linear interpolation
!                        on a same vertical.
!          PVINTWH     - Vertical cubic interpolation weights.
!          PVINTDSH    - Vertical distances for spline interpolation.

!        OUTPUT:
!          PVWV9       - Interpolated 3D quantity at O in the "d-hat" eqn.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINHB.
!        Is called by LAPINEB (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. SMITH, after the subroutine LAINOR.

!     Modifications.
!     --------------
!        Original : AUGUST 2002.
!        Modifications:
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana       30-Nov-2004 Spline interpolation
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSVDLAG 
LOGICAL           ,INTENT(IN)    :: LDQMVD 
LOGICAL           ,INTENT(IN)    :: LDQMHVD 
LOGICAL           ,INTENT(IN)    :: LDSPLINEVD
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVWVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVWVL0(KASLB1,KFLDN:KFLDX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0H(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLOH(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLATH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLAH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVERH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTDSH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWV9(KPROMA,0:KFLEV) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWIS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinhb.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LAINORH',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LAINORH') CALL ABOR1('LAINORH: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    CALL OF LARCINHB FOR INTERPOLATIONS.
!              ------------------------------------

IWIS=3

CALL LARCINHB( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & IWIS,KSVDLAG,&
 & LDQMVD,LDQMHVD,LDSPLINEVD,&
 & KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH,PVINTDSH,&
 & PVWVL9,PVWVL0,&
 ! --- OUTPUT --------------------------------------------------------
 & PVWV9,&
 ! --- INPUT-TEST ----------------------------------------------------
 & 'LARCINHB')  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAINORH',1,ZHOOK_HANDLE)
END SUBROUTINE LAINORH
