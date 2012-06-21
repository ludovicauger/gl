SUBROUTINE LARCINHB( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KWISA,KSVDLAG,&
 & LDQMVD,LDQMHVD,&
 & KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH,&
 & PGWSL,PGWSL2,&
 ! --- OUTPUT --------------------------------------------------------
 & PGWF,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LARCINHB    -  semi-LAgrangian scheme:(Interpolation)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme
!       for quantities situated at interface levels, ie. vertical wind.
!       This subroutine is called only if LNHDYN=LGWADV=.TRUE.

!       Abbreviation "vwv" stands for "vertical wind variable".

!       --- Caution !!! ---------------------------------------
!       Case (LPC_NOTR)=(T,T) not yet coded.
!       -------------------------------------------------------

!**   Interface.
!     ----------
!        *CALL* *LARCINHB(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1      - horizontal dimension of SLBUF1.
!          KPROMA      - horizontal dimension.
!          KSTART      - first elt of arrays where computations are performed.
!          KPROF       - depth of work.
!          KFLEV       - vertical dimension.
!          KFLDN       - number of the first field.
!          KFLDX       - number of the last field.
!          KWISA       - switch :
!                        KWISA=3: origin point interp.
!          KSVDLAG     - type of interpolations in the RHS of "vwv" equation.
!          LDQM[X]     - Use three-dimensional quasi-monotone interpolation
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDQMH[X]    - Use quasi-monotone interpolation in the horizontal
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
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
!          PGWSL       - 3D quantity to interpolate at O in "gw" eqn.
!          PGWSL2      - Second quantity to interpolate at O in the "gw" eqn.

!        OUTPUT:
!          PGWF        - Interpolated 3D quantity at O in the "gw" eqn.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAINORH.
!        Calls LAITRI, LAITQMH, LAITQM, LAITLI.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. SMITH, based on subroutine LARCINB.

!     Modifications.
!     --------------
!        Original : AUGUST 2002
!        Modifications:
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSVDLAG 
LOGICAL           ,INTENT(IN)    :: LDQMVD 
LOGICAL           ,INTENT(IN)    :: LDQMHVD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0H(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLOH(KPROMA,0:KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLATH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLAH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVERH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWH(KPROMA,0:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGWF(KPROMA,0:KFLEV) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGWF(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "laitli.intfb.h"
#include "laitqm.intfb.h"
#include "laitqmh.intfb.h"
#include "laitri.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LARCINHB',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LARCINHB') CALL ABOR1('LARCINHB: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    ORIGIN POINT INTERPOLATIONS.
!              ----------------------------

IF (KWISA == 3) THEN

  ! * Vertical divergence equation.
  IF(.NOT.LDQMHVD.AND..NOT.LDQMVD) THEN
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV+1,KFLDN,&
     & KFLDX,PDLATH,PCLAH,PDLOH,KL0H(1,0,0),PDVERH,PVINTWH,&
     & PGWSL,PGWF)  
  ELSEIF(LDQMVD) THEN
    CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV+1,KFLDN,&
     & KFLDX,PDLATH,PCLAH,PDLOH,KL0H(1,0,0),PDVERH,PVINTWH,&
     & PGWSL,PGWF)  
  ELSE
    CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV+1,KFLDN,&
     & KFLDX,PDLATH,PCLAH,PDLOH,KL0H(1,0,0),PDVERH,PVINTWH,&
     & PGWSL,PGWF)  
  ENDIF

  IF (KSVDLAG == 3) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV+1,KFLDN,&
     & KFLDX,PDLATH,PDLOH(1,0,1),KL0H(1,0,1),PDVERH,&
     & PGWSL2,ZGWF)  
    PGWF(KSTART:KPROF,0:KFLEV)= &
     & PGWF(KSTART:KPROF,0:KFLEV)+ZGWF(KSTART:KPROF,0:KFLEV)  
  ENDIF

ELSE

  CALL ABOR1('LARCINHB: called with bad KWISA.')

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINHB',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINHB

