SUBROUTINE LAITRE_GFL(&
 & KASLB1,KPROMA,&
 & KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KHVI,&
 & CDINT,LDSLHD,&
 & KL0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,PVINTDS,&
 & PVDERW,PHVW,&
 & PKAPPA,PXSL,PXSPSL,&
 ! --- OUTPUT --------------------------------------------------------
 & POUT,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LAITRE_GFL    -  semi-LAgrangian scheme:
!                       Origin point interpolations for GFL
!                       variables.

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme
!       relevant to the GFL fields.

!**   Interface.
!     ----------
!        *CALL* *LAITRE_GFL(......)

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
!          KHVI        - 1/0: Cubic Hermite vert. interp. are needed/not needed
!          CDINT       - kind of interpolation used.
!          LDSLHD      - switch: .T. = interpolation defined by CDINT.
!                                .F. = normal interpolation, even when
!                                CDINT defines SLHD.
!          KL0         - index of the four western points
!                        of the 16 points interpolation grid.
!          PDLO        - weights (distances) for horizontal interpolation
!                        on a same longitude.
!          PDLAT       - weight (distance) for horizontal interpolation
!                        on a same latitude.
!          PCLA        - weights (distances) for horizontal cubic interpolation
!                        on a same latitude.
!          KLEV        - lower level of the vertical interpolation
!                        grid needed for vertical interpolations.
!          PDVER       - weights (distances) for vertical linear interpolation
!                        on a same vertical.
!          PVINTW      - Vertical cubic interpolation weights.
!          PVINTWS     - Vertical spline interpolation weights.
!          PVINTDS     - Vertical distances for spline.
!          PVDERW      - weights to compute vertical derivatives necessary for
!                        Hermite cubic vertical interpolation.
!          PHVW        - Hermite vertical cubic interpolation weights.
!          PKAPPA      - kappa function controlling mergence in the SLHD scheme
!          PXSL        - Quantity to interpolate at O in U-wind eqn.
!          PXSPSL      - Spline representation of above.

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

!        Called by LARCINB.
!        Calls  LAITSP,LAITSPQM,LAITSPQMH,
!               LAIHVT,LAIHVTQM,LAIHVTQMH,
!               LAITVSPCQM,
!               LAITRI,LAITQM,LAITQMH,
!               LAITSLDSP,LAITSLDSPQM,LAITSLDSPQMH,
!               LAITSLD,LAITSLDQM,LAITSLDQMH

!     Reference.
!     ----------

!     Author.
!     -------
!        F. VANA and K. YESSAD
!        Meteo-France 

! Modifications
! -------------
!   Original : NOVEMBER 2004.
!
!------------------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
CHARACTER(LEN=12) ,INTENT(IN)    :: CDINT
LOGICAL           ,INTENT(IN)    :: LDSLHD
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,2:4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWS(KPROMA,KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTDS(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVDERW(KPROMA,KFLEV,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHVW(KPROMA,KFLEV,4*KHVI) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSPSL(KASLB1,KFLDN:KFLDX) 

REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 

CHARACTER(LEN=10) ,INTENT(IN)    :: CDLOCK

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INDEX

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
#include "laihvtqm.intfb.h"
#include "laihvtqmh.intfb.h"
#include "laihvt.intfb.h"
#include "laitvspcqm.intfb.h"
#include "laitqm.intfb.h"
#include "laitqmh.intfb.h"
#include "laitri.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GFL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAITRE_GFL') CALL ABOR1('LAITRE_GFL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    ORIGIN POINT INTERPOLATIONS FOR GFL VARIABLES.
!              ----------------------------------------------

! * The interpolations are tri-dimensional ones.
!   Remark: the available "high order" interpolators are
!   LAITSP,LAITSPQM,LAITSPQMH,
!   LAIHVT,LAIHVTQM,LAIHVTQMH,
!   LAITVSPCQM,
!   LAITRI,LAITQM,LAITQMH,
!   and their diffusive counterparts:
!   LAITSLDSP,LAITSLDSPQM,LAITSLDSPQMH,
!   (LAITSLDHVT,LAITSLDHVTQM,LAITSLDHVTQMH,
!    LAITSLDVSPCQM are not coded yet)
!   LAITSLD,LAITSLDQM,LAITSLDQMH
!   for these variables; the trilinear interpolator is LAITLI.

INDEX=0

! * SLHD INTERPOLATIONS *
!  Needs to be confirmed by the LDSLHD switch. Otherwise
!  interpolation is performed by their non-diffusive counterparts.

!  *** Spline "SP"

IF(CDINT == 'LAITSLDSPQM ') THEN
  INDEX=INDEX+1
  IF(LDSLHD) THEN
    CALL LAITSLDSPQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
      & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
      & PKAPPA,PXSL,POUT)
  ELSE
    CALL LAITSPQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
      & KFLDN,KFLDX,&
      & PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
      & PXSL,POUT)
  ENDIF
ELSEIF(CDINT == 'LAITSLDSPQMH') THEN
  INDEX=INDEX+1
  IF(LDSLHD) THEN
    CALL LAITSLDSPQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
      & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
      & PKAPPA,PXSL,POUT)
  ELSE
    CALL LAITSPQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
      & KFLDN,KFLDX,&
      & PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
      & PXSL,POUT)
  ENDIF
ELSEIF(CDINT == 'LAITSLDSP   ') THEN
  INDEX=INDEX+1
  IF(LDSLHD) THEN
    CALL LAITSLDSP(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
      & KFLDX,PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
      & PKAPPA,PXSL,POUT)
  ELSE
    CALL LAITSP(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
      & KFLDN,KFLDX,&
      & PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
      & PXSL,POUT)
  ENDIF
ENDIF

!  NOTE: The SLHD versions of the LAIHVT* and LAITVSPCQM 
!        interpolations are currently not coded.

!  *** Cubic

IF(CDINT == 'LAITSLDQM   ') THEN
  INDEX=INDEX+1
  IF(LDSLHD) THEN
    CALL LAITSLDQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
      & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
      & PKAPPA,PXSL,POUT)
  ELSE
    CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
      & KFLDN,KFLDX,&
      & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
      & PXSL,POUT)
  ENDIF
ELSEIF(CDINT == 'LAITSLDQMH  ') THEN
  INDEX=INDEX+1
  IF(LDSLHD) THEN
    CALL LAITSLDQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
      & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
      & PKAPPA,PXSL,POUT)  
  ELSE
    CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
      & KFLDN,KFLDX,&
      & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
      & PXSL,POUT)
  ENDIF
ELSEIF(CDINT == 'LAITSLD     ') THEN
  INDEX=INDEX+1
  IF(LDSLHD) THEN
    CALL LAITSLD(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
      & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
      & PKAPPA,PXSL,POUT)  
  ELSE
    CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
      & KFLDN,KFLDX,&
      & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
      & PXSL,POUT)
  ENDIF
ENDIF

! * NO SLHD INTERPOLATION *

!  *** Spline "SP"

IF(CDINT == 'LAITSPQM    ') THEN
  INDEX=INDEX+1
  CALL LAITSPQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,KFLDX,&
    & PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
    & PXSL,POUT)
ELSEIF(CDINT == 'LAITSPQMH   ') THEN
  INDEX=INDEX+1
  CALL LAITSPQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,KFLDX,&
    & PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
    & PXSL,POUT)
ELSEIF(CDINT == 'LAITSP      ') THEN
  INDEX=INDEX+1
  CALL LAITSP(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,KFLDX,&
    & PDLAT,PDLO,KL0(1,1,0),PDVER,PVINTDS,&
    & PXSL,POUT)
ENDIF

!  *** Hermite cubic on the vertical "HVT"

IF(CDINT == 'LAIHVTQM    ') THEN 
  INDEX=INDEX+1
  CALL LAIHVTQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
    & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVDERW,&
    & PHVW,PXSL,POUT)
ELSEIF(CDINT == 'LAIHVTQMH   ') THEN
  INDEX=INDEX+1
  CALL LAIHVTQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,&
    & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVDERW,&
    & PHVW,PXSL,POUT)
ELSEIF(CDINT == 'LAIHVT      ') THEN
  INDEX=INDEX+1
  CALL LAIHVT(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
    & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVDERW,&
    & PHVW,PXSL,POUT)
ENDIF

!  *** Spline "VSPC"

IF(CDINT == 'LAITVSPCQM  ') THEN
  INDEX=INDEX+1
  CALL LAITVSPCQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
    & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),KLEV,PDVER,PVINTWS,&
    & PXSPSL,POUT,&
    & PXSL)
ENDIF

!  *** Cubic

IF(CDINT == 'LAITQM      ') THEN
  INDEX=INDEX+1
  CALL LAITQM(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,KFLDX,&
    & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
    & PXSL,POUT)
ELSEIF(CDINT == 'LAITQMH     ') THEN
  INDEX=INDEX+1
  CALL LAITQMH(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,KFLDX,&
    & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
    & PXSL,POUT)
ELSEIF(CDINT == 'LAITRI      ') THEN
  INDEX=INDEX+1
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
    & KFLDN,KFLDX,&
    & PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
    & PXSL,POUT)
ENDIF

!*       2.    SOME SECURITY AT THE END
!        ------------------------------

IF(INDEX == 0) CALL ABOR1('LAITRE_GFL: UNKNOWN INTERPOLATION TYPE')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRE_GFL',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRE_GFL
