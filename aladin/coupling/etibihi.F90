SUBROUTINE ETIBIHI(KDLUN,KDLON,KDGUN,KDGL,KNUBI,KDLUX,KDGUX,&
 & KSTART,KDLSM,KDGSA,KDGEN,PGPBI,LDBIX,LDBIY,KULOUT)  

!****   tool  ETIBIHI : Doubly-periodicisation : isotropic spline
!       -------------   method.

!   purpose  :
!   --------
!     KNUBI  horizontal fields which are known on C U I,
!     are extended over E, in order to obtain  doubly-periodic
!     fields.
!     IF LDBIX is equal .TRUE. , then the fields are periodicise
!     in the x ( or longitude ) direction.  If it is not the case,
!     KDLUX must be equal to KDLON.
!     IF LDBIY is equal .TRUE. , then the fields are periodicise
!     in the y ( or latitude ) direction.   If it is not the case,
!     KDGUX must be equal to KDGL.

!*     *CALL*   *ETIBIHI(KDLUN,KDLON,KDGUN,KDGL,KNUBI,KDLUX,KDGUX,
!    S         KSTART,KDLSM,KDGSA,KDGEN,PGPBI,LDBIX,LDBIY,KULOUT)

!      externals :
!      ----------
!      ESHFT   ensuring correct results when C+I domain is shifted
!      ESPLIN  spline extension
!      ESMOOTH smoothing across to get isotropy.

!      explicit arguments :
!      ------------------
!     KDLUN : lower bound for the x (or longitude) dimension
!             of the gridpoint array
!     KDLON : upper bound for the x (or longitude) dimension
!             of the gridpoint array on C U I U E
!     KDGUN : lower bound for the y (or latitude) dimension
!             of the gridpoint array
!     KDGL : upper bound for the y (or latitude) dimension
!             of the gridpoint array on C U I U E
!     KNUBI : number of horizontal fields to doubly-periodicise.
!     KDLUX : upper bound for the x (or longitude) dimension
!             of  C U I.
!     KDGUX : upper bound for the y (or latitude) dimension
!             of  C U I.
!     KSTART : first  dimension in x direction of g-p array
!     KDLSM  : second dimension in x direction of g-p array
!     KDGSA  : first dimension index in y of g-p array
!     KDGEN  :  last dimension index in y of g-p array
!     PGPBI : gridpoint array on C U I U E.
!     LDBIX  : logical to periodicize or not
!             in the x ( or longitude ) direction.
!     LDBIY  : logical to periodicize  or not
!             in the y ( or latitude ) direction.
!     KULOUT : Number of output unit for diagnostic prints

!      references :
!      ----------

!      author :
!      ------
!          V. Ducrocq
!      modification :
!      ------------
!          V. Ivanovici 30/06/1992
!          R. Bubnova   30/09/1992: Introduction of other method (spline-
!                                   isotropic), change of dimensioning,
!                                   some cleaning.
!          R. Bubnova   17/01/1995: Dropping non vivable options, cleaning.
!          Checked  95-06-04 :  F90-LD
!          R. Bubnova   20/06/1997: Dropping the 'shift' option.

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KNUBI! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KSTART! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KDLSM! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KDGSA! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KDGEN! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLON ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGL ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KDLUX ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KDGUX ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGPBI(KSTART:KDLSM,KNUBI,KDGSA:KDGEN) ! UNDETERMINED INTENT
LOGICAL                          :: LDBIX ! UNDETERMINED INTENT
LOGICAL                          :: LDBIY ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KULOUT ! Argument NOT used
!      arrays :
!     --------
REAL(KIND=JPRB) :: ZALFA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "esmooth.intfb.h"
#include "esplin.intfb.h"

!*         1. DOUBLY-PERIODICISE :
!             ------------------

IF (LHOOK) CALL DR_HOOK('ETIBIHI',0,ZHOOK_HANDLE)
ZALFA = 0.0_JPRB
CALL ESPLIN(1,KDLON,1,KDGL,KDLUX,KDGUX,KSTART,&
 & KDLSM,KDGSA,KDGEN,KNUBI,PGPBI,ZALFA,LDBIX,LDBIY)  
CALL ESMOOTH(1,KDLON,1,KDGL,KDLUX,KDGUX,KSTART,&
 & KDLSM,KDGSA,KDGEN,KNUBI,PGPBI,LDBIX,LDBIY)  

IF (LHOOK) CALL DR_HOOK('ETIBIHI',1,ZHOOK_HANDLE)
END SUBROUTINE ETIBIHI

