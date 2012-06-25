SUBROUTINE LARCINHB( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KWISA,KSVDLAG,&
 & LDQMVD,LDQMHVD,&
 & KL0H,PDLOH,PCLOH,PCLOHSLD,PDLATH,PCLAH,PCLAHSLD, &
 & PDVERH,PVINTWH,PVINTWHSLD, &
 & PGWSL,PGWSL2,&
 ! --- OUTPUT --------------------------------------------------------
 & PGWF,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

! LARCINHB - semi-LAgrangian scheme (Interpolation)

! Purpose
! -------
!   LARCINHB - semi-Lagrangian scheme: origin point interpolations
!   for quantities situated at interface levels, i.e. vertical wind.
!   This subroutine is called only if LNHDYN=LGWADV=.TRUE., LVERTFE=F.

!   Abbreviation "vwv" stands for "vertical wind variable".

! Interface
! ---------
!   INPUT:
!     KASLB1      - horizontal dimension of SLBUF1.
!     KPROMA      - horizontal dimension.
!     KSTART      - first elt of arrays where computations are performed.
!     KPROF       - depth of work.
!     KFLEV       - vertical dimension.
!     KFLDN       - number of the first field.
!     KFLDX       - number of the last field.
!     KWISA       - switch :
!                   KWISA=3: origin point interp.
!     KSVDLAG     - type of interpolations in the RHS of "vwv" equation.
!     LDQM[X]     - Use three-dimensional quasi-monotone interpolation
!                   for field X (Wind,Temp,Pressure,Q,passive Variables,
!                   NH variables).
!     LDQMH[X]    - Use quasi-monotone interpolation in the horizontal
!                   for field X (Wind,Temp,Pressure,Q,passive Variables,
!                   NH variables).
!     KL0H        - index of the four western points
!                   of the 16 points interpolation grid.
!     PDLOH       - weights (distances) for horizontal interpolation
!                   on a same longitude.
!     PDLATH      - weight (distance) for horizontal interpolation
!                   on a same latitude.
!     PCLAH       - weights (distances) for horizontal cubic interpolation
!                   on a same latitude.
!     PDVERH      - weights (distances) for vertical linear interpolation
!                   on a same vertical.
!     PVINTWH     - Vertical cubic interpolation weights.
!     PGWSL       - 3D quantity to interpolate at O in "gw" eqn.
!     PGWSL2      - Second quantity to interpolate at O in the "gw" eqn.

!   OUTPUT:
!     PGWF        - Interpolated 3D quantity at O in the "gw" eqn.

!   INPUT-TEST:
!     CDLOCK      - contains the name of the current subroutine;
!                   is used to check the number of dummy arguments.

! Externals
! ---------
!   ABOR1
!   LAITRE_GMV
!   LAITLI

! Method
! ------

! Reference
! ---------

! Author
! ------
!      Aug-2002 C. SMITH, based on subroutine LARCINB.

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning!
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   19-Nov-2004 F. Vana    introducing splines and LAITRE_GMV
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   28-Aug-2007 F. Vana    removing splines
!   30-Jun-2008 J. Masek   Dataflow for new SLHD interpolators.
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMDYNA  , ONLY : LSLHD_SVD
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

!------------------------------------------------------------------------------

IMPLICIT NONE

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0H(KPROMA,0:KFLEV-1,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLOH(KPROMA,0:KFLEV-1,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLOH(KPROMA,0:KFLEV-1,3,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLOHSLD(KPROMA,0:KFLEV-1,3,2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLATH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLAH(KPROMA,0:KFLEV-1,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLAHSLD(KPROMA,0:KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVERH(KPROMA,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWH(KPROMA,0:KFLEV-1,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWHSLD(KPROMA,0:KFLEV-1,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGWF(KPROMA,1:KFLEV) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZGWF(KPROMA,1:KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laitre_gmv.intfb.h"
#include "laitli.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINHB',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

! CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINHB') CALL ABOR1('LARCINHB: BAD NUMBER OF ARGUMENTS!')

!------------------------------------------------------------------------------

! 1. ORIGIN POINT INTERPOLATIONS.

IF (KWISA == 3) THEN

  ! * Vertical divergence equation.
  CALL LAITRE_GMV(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
   & LSLHD_SVD,LDQMVD,LDQMHVD, &
   & KL0H(1,0,0),PDLOH,PCLOH,PCLOHSLD, &
   & PDLATH,PCLAH,PCLAHSLD,PVINTWH,PVINTWHSLD, &
   & PGWSL,PGWF,'LAITRE_GMV')

  IF (KSVDLAG == 3) THEN
    CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLATH,PDLOH(1,0,1),KL0H(1,0,1),PDVERH,&
     & PGWSL2,ZGWF)  
    PGWF(KSTART:KPROF,1:KFLEV)= &
     & PGWF(KSTART:KPROF,1:KFLEV)+ZGWF(KSTART:KPROF,1:KFLEV)  
  ENDIF

ELSE

  CALL ABOR1('LARCINHB: called with bad KWISA.')

ENDIF

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINHB',1,ZHOOK_HANDLE)

END SUBROUTINE LARCINHB

