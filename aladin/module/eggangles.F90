MODULE EGGANGLES

! Version 2000.0208 by JD GRIL

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! DOC !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  All these functions make a package tool for angle.
!  In functions where appears DOM and UNIT indicate the domain of validity :
!         DOM     UNIT           Longitudes           Latitudes
!         "-+"    "D"          [-180.0,180.0[       [-90.0,90.0]
!         "0+"    "D"             [0.0,360.0[       [-90.0,90.0]
!         "-+"    "R"             [-pi,pi[        [-pi/2.0,pi/2.0] 
!         "0+"    "R"              [0,pi[         [-pi/2.0,pi/2.0]
!  (defaults values are DOM = "-+" and UNIT = "D").

!  All functions work for scalar or one dimensional array in input.

!  -1- ANGLE_DOMAIN function

!->function ANGLE_DOMAIN(ALPHA,PI,DOM,UNIT)

!     Converts longitudes in UNIT values under choisen DOMain.
!     The input (ALPHA) is a longitude (REAL) or a LOLA type structure ( or
!     array of them). The output has the same type than the input.       

!  -2- VAL_ functions

!->integer function VAL_LAT(LAT,NUM_ERR,PI,UNIT)

!     Test validity of LAT [-90.0,90.0] 
!     Return -1 or NUM_ERR if it's present in error case, 1 if it's ok.

!->integer function VAL_LON(LON,NUM_ERR,PI,DOM,UNIT)

!     Test validity of LON [-180.0,180.0[ or [0.0,360.0[ 
!     Return -1 or NUM_ERR if it's present in error case, 1 if it's ok.

!->integer function VAL_COORD(PT_COORD,NUM_ERR,PI,DOM,UNIT) 

!     Test validity of LAT [-90.0,90.0] and LON [-180.0,180.0[ or [0.0,360.0[
!     (depends the value of DOM) of a PT_COORD structure of type LOLA (in UNIT).
!     Return -1 or NUM_ERR if it's present in error case, 1 if it's ok.

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Author : Jean-Daniel GRIL , CNRM/GMAP/EXT , Febrary 08 2000

! Modified:
! In April 2001 by M. Janousek (A few modifs to port the deck to the model code)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! ******************* Definition of parameters **********************************

!     Include Kinds
!     -------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

#define _IONE_ 1_JPIM
#define _ITWO_ 2_JPIM

#define _PIDG_ 180.0_JPRB
#define _90DG_ 90.0_JPRB

IMPLICIT NONE

! ******************* Definition of type ****************************************

TYPE LOLA
REAL(KIND=JPRB)                   :: LON, LAT
END TYPE LOLA

! ******************* Definition of Interface ***********************************

INTERFACE ANGLE_DOMAIN
MODULE PROCEDURE ANGLE_DOMAIN_RS, ANGLE_DOMAIN_LOLAS, ANGLE_DOMAIN_RV, ANGLE_DOMAIN_LOLAV
END INTERFACE
INTERFACE VAL_LAT
MODULE PROCEDURE VAL_LAT_S, VAL_LAT_V
END INTERFACE
INTERFACE VAL_LON
MODULE PROCEDURE VAL_LON_S, VAL_LON_V
END INTERFACE
INTERFACE VAL_COORD
MODULE PROCEDURE VAL_COORD_S, VAL_COORD_V
END INTERFACE

CONTAINS

! =================== FUNCTIONS =================================================

! ******************* Independants functions ************************************

! -------------------------------------------------------------------------------
REAL(KIND=JPRB) FUNCTION ANGLE_DOMAIN_RS(ALPHA,PI,DOM,UNIT) RESULT (BETA)
REAL(KIND=JPRB), INTENT(IN)                                                :: ALPHA
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: CVT, TPI, M
CHARACTER (LEN=2)                             :: TDOM
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_RS',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(DOM)) THEN
  IF ((DOM=='0+').OR.(DOM=='-+')) THEN
    TDOM = DOM
  ELSE
    TDOM = "-+"
  ENDIF
ELSE
  TDOM = "-+"
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

IF (TUNIT=='R') THEN
  CVT = TPI
ELSE
  CVT = _PIDG_
ENDIF

IF (TDOM=='-+') THEN
  M = MOD(ALPHA,CVT)
  BETA = (M-CVT*MOD(INT(ALPHA/CVT),_ITWO_))*SIGN(1.0_JPRB,ALPHA)*SIGN(1.0_JPRB,M)
ELSE
  M = MOD(ALPHA,2.0_JPRB*CVT)
  BETA = M-2.0_JPRB*CVT*(SIGN(0.5_JPRB,ALPHA)-0.5_JPRB)
ENDIF   
IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_RS',1,ZHOOK_HANDLE)
END FUNCTION ANGLE_DOMAIN_RS
! -------------------------------------------------------------------------------
TYPE (LOLA) FUNCTION ANGLE_DOMAIN_LOLAS(ALPHA,PI,DOM,UNIT) RESULT (BETA)
TYPE (LOLA), INTENT(IN)                                           :: ALPHA
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI
CHARACTER (LEN=2)                             :: TDOM
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_LOLAS',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(DOM)) THEN
  IF ((DOM=='0+').OR.(DOM=='-+')) THEN
    TDOM = DOM
  ELSE
    TDOM = "-+"
  ENDIF
ELSE
  TDOM = "-+"
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

BETA%LON = ANGLE_DOMAIN(ALPHA%LON,TPI,TDOM,TUNIT)
BETA%LAT = ALPHA%LAT
IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_LOLAS',1,ZHOOK_HANDLE)
END FUNCTION ANGLE_DOMAIN_LOLAS
! -------------------------------------------------------------------------------
FUNCTION ANGLE_DOMAIN_RV(ALPHA,PI,DOM,UNIT) RESULT (BETA)
REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)                                  :: ALPHA
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
REAL(KIND=JPRB), DIMENSION(SIZE(ALPHA))                                    :: BETA

REAL(KIND=JPRB)                                        :: CVT, TPI
REAL(KIND=JPRB), DIMENSION(SIZE(ALPHA))                :: Z_M
CHARACTER (LEN=2)                             :: TDOM
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_RV',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(DOM)) THEN
  IF ((DOM=='0+').OR.(DOM=='-+')) THEN
    TDOM = DOM
  ELSE
    TDOM = "-+"
  ENDIF
ELSE
  TDOM = "-+"
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

IF (TUNIT=='R') THEN
  CVT = TPI
ELSE
  CVT = _PIDG_
ENDIF

IF (TDOM=='-+') THEN
  Z_M(:) = MOD(ALPHA(:),CVT)
  BETA = (Z_M(:)-CVT*MOD(INT(ALPHA(:)/CVT),_ITWO_))*SIGN(1.0_JPRB,ALPHA(:))*SIGN(1.0_JPRB,Z_M(:))
ELSE
  Z_M(:) = MOD(ALPHA(:),2.0_JPRB*CVT)
  BETA = Z_M(:)-2.0_JPRB*CVT*(SIGN(0.5_JPRB,ALPHA(:))-0.5_JPRB)
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_RV',1,ZHOOK_HANDLE)
END FUNCTION ANGLE_DOMAIN_RV
! -------------------------------------------------------------------------------
FUNCTION ANGLE_DOMAIN_LOLAV(YL_ALPHA,PI,DOM,UNIT) RESULT (YD_BETA)
TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: YL_ALPHA
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (LOLA), DIMENSION(SIZE(YL_ALPHA))                               :: YD_BETA

REAL(KIND=JPRB)                                        :: TPI
CHARACTER (LEN=2)                             :: TDOM
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_LOLAV',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(DOM)) THEN
  IF ((DOM=='0+').OR.(DOM=='-+')) THEN
    TDOM = DOM
  ELSE
    TDOM = "-+"
  ENDIF
ELSE
  TDOM = "-+"
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

YD_BETA(:)%LON = ANGLE_DOMAIN(YL_ALPHA(:)%LON,TPI,TDOM,TUNIT)
YD_BETA(:)%LAT = YL_ALPHA(:)%LAT
IF (LHOOK) CALL DR_HOOK('EGGANGLES:ANGLE_DOMAIN_LOLAV',1,ZHOOK_HANDLE)
END FUNCTION ANGLE_DOMAIN_LOLAV
! -------------------------------------------------------------------------------
INTEGER(KIND=JPIM) FUNCTION VAL_LAT_S(LAT,NUM_ERR,PI,UNIT)
REAL(KIND=JPRB), INTENT(IN)                                                :: LAT
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: NUM_ERR

INTEGER(KIND=JPIM)                                     :: TNE
REAL(KIND=JPRB)                                        :: TPI, LATMXABS
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LAT_S',0,ZHOOK_HANDLE)
IF (PRESENT(NUM_ERR))THEN
  TNE = NUM_ERR
ELSE
  TNE = -_IONE_
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

IF (TUNIT=='R') THEN
  LATMXABS = TPI/2.0_JPRB
ELSE
  LATMXABS = _90DG_
ENDIF

IF ((LAT > LATMXABS).OR.(LAT < -LATMXABS)) THEN
  VAL_LAT_S = TNE
ELSE
  VAL_LAT_S = _IONE_
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LAT_S',1,ZHOOK_HANDLE)

END FUNCTION VAL_LAT_S
! -------------------------------------------------------------------------------
INTEGER(KIND=JPIM) FUNCTION VAL_LAT_V(P_LAT,NUM_ERR,PI,UNIT)
REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)                                  :: P_LAT
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: NUM_ERR

INTEGER(KIND=JPIM)                                     :: TNE
REAL(KIND=JPRB)                                        :: TPI, Z_LATMXABS
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LAT_V',0,ZHOOK_HANDLE)
IF (PRESENT(NUM_ERR))THEN
  TNE = NUM_ERR
ELSE
  TNE = -_IONE_
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

IF (TUNIT=='R') THEN
  Z_LATMXABS = TPI/2.0_JPRB
ELSE
  Z_LATMXABS = _90DG_
ENDIF

IF ((ANY(P_LAT(:) > Z_LATMXABS)).OR.(ANY(P_LAT(:) < -Z_LATMXABS))) THEN
  VAL_LAT_V = TNE
ELSE
  VAL_LAT_V = _IONE_
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LAT_V',1,ZHOOK_HANDLE)

END FUNCTION VAL_LAT_V
! -------------------------------------------------------------------------------
INTEGER(KIND=JPIM) FUNCTION VAL_LON_S(LON,NUM_ERR,PI,DOM,UNIT)
REAL(KIND=JPRB), INTENT(IN)                                                :: LON 
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: NUM_ERR

INTEGER(KIND=JPIM)                                     :: TNE
REAL(KIND=JPRB)                                        :: TPI, CVT, S, LONMIN, LONMAX 
CHARACTER (LEN=2)                             :: TDOM
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LON_S',0,ZHOOK_HANDLE)
IF (PRESENT(NUM_ERR))THEN
  TNE = NUM_ERR
ELSE
  TNE = -_IONE_
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(DOM)) THEN
  IF ((DOM=='0+').OR.(DOM=='-+')) THEN
    TDOM = DOM
  ELSE
    TDOM = "-+"
  ENDIF
ELSE
  TDOM = "-+"
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

IF (TUNIT=='R') THEN
  CVT      = TPI
ELSE
  CVT      = _PIDG_
ENDIF
IF (TDOM=='-+') THEN
  S = -1.0_JPRB
ELSE
  S = 0.0_JPRB
ENDIF
LONMIN = S*CVT
LONMAX =(2.0_JPRB+S)*CVT
        
IF ((LON < LONMIN).OR.(LON >= LONMAX)) THEN
  VAL_LON_S = TNE
ELSE
  VAL_LON_S = _IONE_
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LON_S',1,ZHOOK_HANDLE)
END FUNCTION VAL_LON_S
! -------------------------------------------------------------------------------
INTEGER(KIND=JPIM) FUNCTION VAL_LON_V(P_LON,NUM_ERR,PI,DOM,UNIT)
REAL(KIND=JPRB), DIMENSION(:), INTENT(IN)                                  :: P_LON 
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: NUM_ERR

INTEGER(KIND=JPIM)                                     :: TNE
REAL(KIND=JPRB)                                        :: TPI, Z_CVT, Z_S, Z_LONMIN, Z_LONMAX 
CHARACTER (LEN=2)                             :: TDOM
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LON_V',0,ZHOOK_HANDLE)
IF (PRESENT(NUM_ERR))THEN
  TNE = NUM_ERR
ELSE
  TNE = -_IONE_
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(DOM)) THEN
  IF ((DOM=='0+').OR.(DOM=='-+')) THEN
    TDOM = DOM
  ELSE
    TDOM = "-+"
  ENDIF
ELSE
  TDOM = "-+"
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF

IF (TUNIT=='R') THEN
  Z_CVT      = TPI
ELSE
  Z_CVT      = _PIDG_
ENDIF
IF (TDOM=='-+') THEN
  Z_S = -1.0_JPRB
ELSE
  Z_S = 0.0_JPRB
ENDIF
Z_LONMIN = Z_S*Z_CVT
Z_LONMAX =(2.0_JPRB+Z_S)*Z_CVT
        
IF ((ANY(P_LON(:) < Z_LONMIN)).OR.(ANY(P_LON(:) >= Z_LONMAX))) THEN
  VAL_LON_V = TNE
ELSE
  VAL_LON_V = _IONE_
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_LON_V',1,ZHOOK_HANDLE)
END FUNCTION VAL_LON_V
! -------------------------------------------------------------------------------
INTEGER(KIND=JPIM) FUNCTION VAL_COORD_S(PT_COORD,NUM_ERR,PI,DOM,UNIT)
TYPE (LOLA), INTENT(IN)                                           :: PT_COORD  
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: NUM_ERR

INTEGER(KIND=JPIM)                                     :: TNE
REAL(KIND=JPRB)                                        :: TPI
CHARACTER (LEN=2)                             :: TDOM
CHARACTER (LEN=1)                             :: TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_COORD_S',0,ZHOOK_HANDLE)
IF (PRESENT(NUM_ERR))THEN
  TNE = NUM_ERR
ELSE
  TNE = -_IONE_
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(DOM)) THEN
  IF ((DOM=='0+').OR.(DOM=='-+')) THEN
    TDOM = DOM
  ELSE
    TDOM = "-+"
  ENDIF
ELSE
  TDOM = "-+"
ENDIF
IF (PRESENT(UNIT)) THEN
  IF ((UNIT=='R').OR.(UNIT=='D')) THEN
    TUNIT = UNIT
  ELSE
    TUNIT = "D"
  ENDIF
ELSE
  TUNIT = "D"
ENDIF
       
IF ((VAL_LON(PT_COORD%LON,NUM_ERR,TPI,TDOM,TUNIT) == _IONE_).AND.(VAL_LAT(PT_COORD%LAT,NUM_ERR,TPI,TUNIT) == _IONE_)) THEN
  VAL_COORD_S = _IONE_
ELSE
  VAL_COORD_S = TNE
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_COORD_S',1,ZHOOK_HANDLE)
END FUNCTION VAL_COORD_S
! -------------------------------------------------------------------------------
INTEGER(KIND=JPIM) FUNCTION VAL_COORD_V(YD_PT_COORD,K_NUM_ERR,PI,CD_DOM,CD_UNIT)
TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: YD_PT_COORD  
CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: CD_DOM
CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: CD_UNIT
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: K_NUM_ERR

INTEGER(KIND=JPIM)                                     :: I_TNE
REAL(KIND=JPRB)                                        :: Z_TPI
CHARACTER (LEN=2)                             :: CL_TDOM
CHARACTER (LEN=1)                             :: CL_TUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_COORD_V',0,ZHOOK_HANDLE)
IF (PRESENT(K_NUM_ERR))THEN
  I_TNE = K_NUM_ERR
ELSE
  I_TNE = -_IONE_
ENDIF
IF (PRESENT(PI)) THEN
  Z_TPI = PI
ELSE
  Z_TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (PRESENT(CD_DOM)) THEN
  IF ((CD_DOM=='0+').OR.(CD_DOM=='-+')) THEN
    CL_TDOM = CD_DOM
  ELSE
    CL_TDOM = "-+"
  ENDIF
ELSE
  CL_TDOM = "-+"
ENDIF
IF (PRESENT(CD_UNIT)) THEN
  IF ((CD_UNIT=='R').OR.(CD_UNIT=='D')) THEN
    CL_TUNIT = CD_UNIT
  ELSE
    CL_TUNIT = "D"
  ENDIF
ELSE
  CL_TUNIT = "D"
ENDIF
       
IF ((VAL_LON(YD_PT_COORD(:)%LON,K_NUM_ERR,Z_TPI,CL_TDOM,CL_TUNIT) == _IONE_).AND.(VAL_LAT(YD_PT_COORD(:)%LAT,K_NUM_ERR,Z_TPI,CL_TUNIT) == _IONE_)) THEN
  VAL_COORD_V = _IONE_
ELSE
  VAL_COORD_V = I_TNE
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGANGLES:VAL_COORD_V',1,ZHOOK_HANDLE)
END FUNCTION VAL_COORD_V
! -------------------------------------------------------------------------------
END MODULE EGGANGLES
