SUBROUTINE LAITRE_GMV(&
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,&
 & KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & LDSLHD, LDSPLINE, LDQM, LDQMH,&
 & KL0,PDLO,&
 & PDLAT,PCLA,PDVER,PVINTW,PVINTDS,&
 & PKAPPA,PXSL,&
 ! --- OUTPUT --------------------------------------------------------
 & POUT,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LAITRE_GMV    -  semi-LAgrangian scheme:
!                       Origin point interpolations for GMV
!                       and some miscellaneous variables.

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LAITRE_GMV(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1      - horizontal dimension of SLBUF1.
!          KPROMA      - horizontal dimension.
!          KSTART      - first element of arrays where
!                        computations are performed.
!          KPROF       - depth of work.
!          KFLEV       - vertical dimension.
!          KFLDN       - number of the first field.
!          KFLDX       - number of the last field.
!          LDSLHD      - switch: .T. = diffusive interpolation;
!                                .F. = normal interpolation.
!          LDSPLINE    - use splines for 32 points interpolation
!                        (otherwise just Lagrangian cubic interpolations
!                         are used)
!          LDQM        - use three-dimensional quasi-monotone interpolation
!          LDQMH       - use quasi-monotone interpolation in the horizontal
!          KL0         - index of the four western points
!                        of the 16 points interpolation grid.
!          PDLO        - weights (distances) for horizontal interpolation
!                        on a same longitude.
!          PDLAT       - weight (distance) for horizontal interpolation
!                        on a same latitude.
!          PCLA        - weights (distances) for horizontal cubic interpolation
!                        on a same latitude.
!          PDVER       - weights (distances) for vertical linear interpolation
!                        on a same vertical.
!          PVINTW      - Vertical cubic interpolation weights.
!          PVINTDS     - Vertical distances for spline interpolation.
!          PKAPPA      - kappa function controlling mergence in the SLHD scheme
!          PXSL        - Quantity to interpolate at O.

!        OUTPUT:
!          POUT        - Interpolated quantity at O.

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

!        Called by LARCINB
!        Calls LAITRI, LAITQMH, LAITQM,
!              LAITSP, LAITSPQMH, LAITSPQM,
!              LAITSLD, LAITSLDQMH, LAITSLDQM,
!              LAITSLDSP, LAITSLDSPQMH, LAITSLDSPQM.

!     Reference.
!     ----------

!     Author.
!     -------
!        F. VANA and K. Yessad
!        Meteo-France

! Modifications
! -------------
!   Original : NOVEMBER 2004
!   Modifications:
!------------------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSPLINE
LOGICAL           ,INTENT(IN)    :: LDQM
LOGICAL           ,INTENT(IN)    :: LDQMH
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTDS(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 
CHARACTER(LEN=10) ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laitsldspqm.intfb.h"
#include "laitsldspqmh.intfb.h"
#include "laitsldsp.intfb.h"
#include "laitsldqm.intfb.h"
#include "laitsldqmh.intfb.h"
#include "laitsld.intfb.h"
#include "laitspqm.intfb.h"
#include "laitspqmh.intfb.h"
#include "laitsp.intfb.h"
#include "laitqm.intfb.h"
#include "laitqmh.intfb.h"
#include "laitri.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GMV',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAITRE_GMV') CALL ABOR1('LAITRE_GMV: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    ORIGIN POINT INTERPOLATIONS FOR GMV AND SOME
!              MISCELLANEOUS VARIABLES.
!              ----------------------------------------------

! * The interpolations are tri-dimensional ones.
!   Remark: the available "high order" interpolators are
!   either LAITSLDQM,LAITSLDQMH and LAITSLD if SLHD diffusion,
!   LAITQM,LAITQMH and LAITRI otherwise for the lagrangian
!   cubic interpolatores or LAITSLDSPQM,LAITSLDSPQMH and
!   LAITSLDSP if SLHD diffusion, LAITSPQM,LAITSPQMH and
!   LAITSP otherwise for 4-points natural spline interpolatores;
!   the trilinear interpolator is LAITLI.
!   For each quantity which has to be interpolated by a
!   "high order" interpolation, the code is generally written as follows:
!     IF (LDSLHD) THEN
!       IF(LDSPLINE) THEN
!         IF(LDQM) THEN
!           CALL LAITSLDSPQM
!         ELSEIF(LDQMH) THEN
!           CALL LAITSLDSPQMH
!         ELSE
!           CALL LAITSLDSP
!         ENDIF
!       ELSE
!         IF(LDQM) THEN
!           CALL LAITSLDQM
!         ELSEIF(LDQMH) THEN
!           CALL LAITSLDQMH
!         ELSE
!           CALL LAITSLD
!         ENDIF
!       ENDIF
!     ELSE
!       IF(LDSPLINE) THEN
!         IF(LDQM) THEN
!           CALL LAITSPQM
!         ELSEIF(LDQMH) THEN
!           CALL LAITSPQMH
!         ELSE
!           CALL LAITSP
!         ENDIF
!       ELSE
!         IF(LDQM) THEN
!           CALL LAITQM
!         ELSEIF(LDQMH) THEN
!           CALL LAITQMH
!         ELSE
!           CALL LAITRI
!         ENDIF
!       ENDIF
!     ENDIF

IF(LDSLHD) THEN
  IF(LDSPLINE) THEN
    IF(LDQM) THEN
      CALL LAITSLDSPQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
       & PKAPPA,PXSL,POUT)  
    ELSEIF(LDQMH) THEN
      CALL LAITSLDSPQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
       & PKAPPA,PXSL,POUT)  
    ELSE
      CALL LAITSLDSP(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
       & PKAPPA,PXSL,POUT)  
    ENDIF
  ELSE
    IF(LDQM) THEN
      CALL LAITSLDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PKAPPA,PXSL,POUT)  
    ELSEIF(LDQMH) THEN
      CALL LAITSLDQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PKAPPA,PXSL,POUT)  
    ELSE
      CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PKAPPA,PXSL,POUT)  
    ENDIF
  ENDIF
ELSE
  IF(LDSPLINE) THEN
    IF(LDQM) THEN
      CALL LAITSPQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
       & PXSL,POUT)  
    ELSEIF(LDQMH) THEN
      CALL LAITSPQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
       & PXSL,POUT)  
    ELSE
      CALL LAITSP(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
       & PXSL,POUT)  
    ENDIF
  ELSE
    IF(LDQM) THEN
      CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PXSL,POUT)  
    ELSEIF(LDQMH) THEN
      CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PXSL,POUT)  
    ELSE
      CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
       & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
       & PXSL,POUT)  
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GMV',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRE_GMV
