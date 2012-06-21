MODULE EGGANGLES
!
! Version 2000.0208 by JD GRIL
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! DOC !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  All these functions make a package tool for angle.
!  In functions where appears DOM and UNIT indicate the domain of validity :
!         DOM     UNIT           Longitudes           Latitudes
!         "-+"    "D"          [-180.0,180.0[       [-90.0,90.0]
!         "0+"    "D"             [0.0,360.0[       [-90.0,90.0]
!         "-+"    "R"             [-pi,pi[        [-pi/2.0,pi/2.0] 
!         "0+"    "R"              [0,pi[         [-pi/2.0,pi/2.0]
!  (defaults values are DOM = "-+" and UNIT = "D").
!  
!  All functions work for scalar or one dimensional array in input.
!
!  -1- ANGLE_DOMAIN function
!
!->function ANGLE_DOMAIN(ALPHA,PI,DOM,UNIT)
!
!     Converts longitudes in UNIT values under choisen DOMain.
!     The input (ALPHA) is a longitude (REAL) or a LOLA type structure ( or
!     array of them). The output has the same type than the input.       
!
!  -2- VAL_ functions
!
!->integer function VAL_LAT(LAT,NUM_ERR,PI,UNIT)
!
!     Test validity of LAT [-90.0,90.0] 
!     Return -1 or NUM_ERR if it's present in error case, 1 if it's ok.
!
!->integer function VAL_LON(LON,NUM_ERR,PI,DOM,UNIT)
!
!     Test validity of LON [-180.0,180.0[ or [0.0,360.0[ 
!     Return -1 or NUM_ERR if it's present in error case, 1 if it's ok.
!
!->integer function VAL_COORD(PT_COORD,NUM_ERR,PI,DOM,UNIT) 
!
!     Test validity of LAT [-90.0,90.0] and LON [-180.0,180.0[ or [0.0,360.0[
!     (depends the value of DOM) of a PT_COORD structure of type LOLA (in UNIT).
!     Return -1 or NUM_ERR if it's present in error case, 1 if it's ok.
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Author : Jean-Daniel GRIL , CNRM/GMAP/EXT , Febrary 08 2000
!
! Modified:
! In April 2001 by M. Janousek (A few modifs to port the deck to the model code)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!
! ******************* Definition of parameters **********************************
!
!     Include Kinds
!     -------------
!
#include "tsmbkind.h"
!
#define _IONE_ 1_JPIM
#define _ITWO_ 2_JPIM
!
#define _PIDG_ 180.0_JPRB
#define _90DG_ 90.0_JPRB
!
  IMPLICIT NONE
!
! ******************* Definition of type ****************************************
!
  TYPE LOLA
     REAL_B                   :: LON, LAT
  END TYPE LOLA
!
! ******************* Definition of Interface ***********************************
! 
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
!
! =================== FUNCTIONS =================================================
!
! ******************* Independants functions ************************************
!
! -------------------------------------------------------------------------------
  REAL_B FUNCTION ANGLE_DOMAIN_RS(ALPHA,PI,DOM,UNIT) RESULT (BETA)
    REAL_B, INTENT(IN)                                                :: ALPHA
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: CVT, TPI, M
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    IF (TUNIT=='R') THEN
       CVT = TPI
    ELSE
       CVT = _PIDG_
    END IF

    IF (TDOM=='-+') THEN
       M = MOD(ALPHA,CVT)
       BETA = (M-CVT*MOD(INT(ALPHA/CVT),_ITWO_))*SIGN(_ONE_,ALPHA)*SIGN(_ONE_,M)
    ELSE
       M = MOD(ALPHA,_TWO_*CVT)
       BETA = M-_TWO_*CVT*(SIGN(_HALF_,ALPHA)-_HALF_)
    END IF   
  END FUNCTION ANGLE_DOMAIN_RS
! -------------------------------------------------------------------------------
  TYPE (LOLA) FUNCTION ANGLE_DOMAIN_LOLAS(ALPHA,PI,DOM,UNIT) RESULT (BETA)
    TYPE (LOLA), INTENT(IN)                                           :: ALPHA
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    BETA%LON = ANGLE_DOMAIN(ALPHA%LON,TPI,TDOM,TUNIT)
    BETA%LAT = ALPHA%LAT
  END FUNCTION ANGLE_DOMAIN_LOLAS
! -------------------------------------------------------------------------------
  FUNCTION ANGLE_DOMAIN_RV(ALPHA,PI,DOM,UNIT) RESULT (BETA)
    REAL_B, DIMENSION(:), INTENT(IN)                                  :: ALPHA
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    REAL_B, DIMENSION(SIZE(ALPHA))                                    :: BETA

    REAL_B                                        :: CVT, TPI
    REAL_B, DIMENSION(SIZE(ALPHA))                :: M
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    IF (TUNIT=='R') THEN
       CVT = TPI
    ELSE
       CVT = _PIDG_
    END IF

    IF (TDOM=='-+') THEN
       M(:) = MOD(ALPHA(:),CVT)
       BETA = (M(:)-CVT*MOD(INT(ALPHA(:)/CVT),_ITWO_))*SIGN(_ONE_,ALPHA(:))*SIGN(_ONE_,M(:))
    ELSE
       M(:) = MOD(ALPHA(:),_TWO_*CVT)
       BETA = M(:)-_TWO_*CVT*(SIGN(_HALF_,ALPHA(:))-_HALF_)
    END IF
  END FUNCTION ANGLE_DOMAIN_RV
! -------------------------------------------------------------------------------
  FUNCTION ANGLE_DOMAIN_LOLAV(ALPHA,PI,DOM,UNIT) RESULT (BETA)
    TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: ALPHA
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (LOLA), DIMENSION(SIZE(ALPHA))                               :: BETA

    REAL_B                                        :: TPI
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    BETA(:)%LON = ANGLE_DOMAIN(ALPHA(:)%LON,TPI,TDOM,TUNIT)
    BETA(:)%LAT = ALPHA(:)%LAT
  END FUNCTION ANGLE_DOMAIN_LOLAV
! -------------------------------------------------------------------------------
  INTEGER_M FUNCTION VAL_LAT_S(LAT,NUM_ERR,PI,UNIT)
    REAL_B, INTENT(IN)                                                :: LAT
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: NUM_ERR

    INTEGER_M                                     :: TNE
    REAL_B                                        :: TPI, LATMXABS
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(NUM_ERR))THEN
       TNE = NUM_ERR
    ELSE
       TNE = -_IONE_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    IF (TUNIT=='R') THEN
       LATMXABS = TPI/_TWO_
    ELSE
       LATMXABS = _90DG_
    END IF

    IF ((LAT > LATMXABS).OR.(LAT < -LATMXABS)) THEN
       VAL_LAT_S = TNE
    ELSE
       VAL_LAT_S = _IONE_
    END IF

  END FUNCTION VAL_LAT_S
! -------------------------------------------------------------------------------
  INTEGER_M FUNCTION VAL_LAT_V(LAT,NUM_ERR,PI,UNIT)
    REAL_B, DIMENSION(:), INTENT(IN)                                  :: LAT
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: NUM_ERR

    INTEGER_M                                     :: TNE
    REAL_B                                        :: TPI, LATMXABS
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(NUM_ERR))THEN
       TNE = NUM_ERR
    ELSE
       TNE = -_IONE_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    IF (TUNIT=='R') THEN
       LATMXABS = TPI/_TWO_
    ELSE
       LATMXABS = _90DG_
    END IF

    IF ((ANY(LAT(:) > LATMXABS)).OR.(ANY(LAT(:) < -LATMXABS))) THEN
       VAL_LAT_V = TNE
    ELSE
       VAL_LAT_V = _IONE_
    END IF

  END FUNCTION VAL_LAT_V
! -------------------------------------------------------------------------------
  INTEGER_M FUNCTION VAL_LON_S(LON,NUM_ERR,PI,DOM,UNIT)
    REAL_B, INTENT(IN)                                                :: LON 
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: NUM_ERR

    INTEGER_M                                     :: TNE
    REAL_B                                        :: TPI, CVT, S, LONMIN, LONMAX 
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(NUM_ERR))THEN
       TNE = NUM_ERR
    ELSE
       TNE = -_IONE_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    IF (TUNIT=='R') THEN
       CVT      = TPI
    ELSE
       CVT      = _PIDG_
    END IF
    IF (TDOM=='-+') THEN
       S = -_ONE_
    ELSE
       S = _ZERO_
    END IF
    LONMIN = S*CVT
    LONMAX =(_TWO_+S)*CVT
        
    IF ((LON < LONMIN).OR.(LON >= LONMAX)) THEN
       VAL_LON_S = TNE
    ELSE
       VAL_LON_S = _IONE_
    END IF
  END FUNCTION VAL_LON_S
! -------------------------------------------------------------------------------
  INTEGER_M FUNCTION VAL_LON_V(LON,NUM_ERR,PI,DOM,UNIT)
    REAL_B, DIMENSION(:), INTENT(IN)                                  :: LON 
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: NUM_ERR

    INTEGER_M                                     :: TNE
    REAL_B                                        :: TPI, CVT, S, LONMIN, LONMAX 
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(NUM_ERR))THEN
       TNE = NUM_ERR
    ELSE
       TNE = -_IONE_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF

    IF (TUNIT=='R') THEN
       CVT      = TPI
    ELSE
       CVT      = _PIDG_
    END IF
    IF (TDOM=='-+') THEN
       S = -_ONE_
    ELSE
       S = _ZERO_
    END IF
    LONMIN = S*CVT
    LONMAX =(_TWO_+S)*CVT
        
    IF ((ANY(LON(:) < LONMIN)).OR.(ANY(LON(:) >= LONMAX))) THEN
       VAL_LON_V = TNE
    ELSE
       VAL_LON_V = _IONE_
    END IF
  END FUNCTION VAL_LON_V
! -------------------------------------------------------------------------------
  INTEGER_M FUNCTION VAL_COORD_S(PT_COORD,NUM_ERR,PI,DOM,UNIT)
    TYPE (LOLA), INTENT(IN)                                           :: PT_COORD  
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: NUM_ERR

    INTEGER_M                                     :: TNE
    REAL_B                                        :: TPI
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(NUM_ERR))THEN
       TNE = NUM_ERR
    ELSE
       TNE = -_IONE_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF
       
    IF ((VAL_LON(PT_COORD%LON,NUM_ERR,TPI,TDOM,TUNIT) == _IONE_).AND.(VAL_LAT(PT_COORD%LAT,NUM_ERR,TPI,TUNIT) == _IONE_)) THEN
       VAL_COORD_S = _IONE_
    ELSE
       VAL_COORD_S = TNE
    END IF
  END FUNCTION VAL_COORD_S
! -------------------------------------------------------------------------------
  INTEGER_M FUNCTION VAL_COORD_V(PT_COORD,NUM_ERR,PI,DOM,UNIT)
    TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: PT_COORD  
    CHARACTER (LEN=2), INTENT(IN), OPTIONAL                           :: DOM
    CHARACTER (LEN=1), INTENT(IN), OPTIONAL                           :: UNIT
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: NUM_ERR

    INTEGER_M                                     :: TNE
    REAL_B                                        :: TPI
    CHARACTER (LEN=2)                             :: TDOM
    CHARACTER (LEN=1)                             :: TUNIT

    IF (PRESENT(NUM_ERR))THEN
       TNE = NUM_ERR
    ELSE
       TNE = -_IONE_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (PRESENT(DOM)) THEN
       IF ((DOM=='0+').OR.(DOM=='-+')) THEN
          TDOM = DOM
       ELSE
          TDOM = "-+"
       END IF
    ELSE
       TDOM = "-+"
    END IF
    IF (PRESENT(UNIT)) THEN
       IF ((UNIT=='R').OR.(UNIT=='D')) THEN
          TUNIT = UNIT
       ELSE
          TUNIT = "D"
       END IF
    ELSE
       TUNIT = "D"
    END IF
       
    IF ((VAL_LON(PT_COORD(:)%LON,NUM_ERR,TPI,TDOM,TUNIT) == _IONE_).AND.(VAL_LAT(PT_COORD(:)%LAT,NUM_ERR,TPI,TUNIT) == _IONE_)) THEN
       VAL_COORD_V = _IONE_
    ELSE
       VAL_COORD_V = TNE
    END IF
  END FUNCTION VAL_COORD_V
! -------------------------------------------------------------------------------
END MODULE EGGANGLES
