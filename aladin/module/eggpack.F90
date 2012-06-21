MODULE EGGPACK
!
! Version 2002.1003 by JD GRIL
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! DOC !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! This package contains many usefull functions about Projection in "Tangent 
!Case" for Lambert Conic Comformal, Polar Stereographic and Mercator. A Domain
!Maker subroutine for grid points domain defined by its center is present.
! * The functions are classed in three types :
!  - Independants functions
!  - Specifics functions -| theses functions work for single point data structure
!  - Generics functions  -| or for array of single point data structure (rank of
!                         | array is one)
! * One subroutine to make domain
!
! -1- Decription of Functions :
!
!  -1.1- Independants functions : 
!
!    Theses functions have not direct relations with projection but are usefull 
!    for this package.
!
!->logical function RETURN_PRINT(CODE_ERR,NUM_TEST,AUTO_STOP) 
!
!     Return a logical to know if in case of error the the program will stop
!     or return an error code to the caller depending AUTO_STOP logical flag.
!     In every cases it prints informations (ERROR,WARNING,INFO,OK) contained in
!     CODE_ERR structure of type ERROR and NUM_TEST. It's used in subroutine
!     MAKDO. See how inside. 
!
!->function TYPE_PROJ(REF_COORD)
!
!     Return 1 character (M,L,S) depending the coordinates of reference point
!     REF_COORD structure of type LOLA (in Degrees).
!
!->real function POLE_IS (REF_COORD) 
!
!     Return pole location (South is -1.0, North is 1.0) for Polar Stereographic or
!     Lambert projections (return 0.0 in Mercator : no sense) depending the coor-
!     dinates of reference point REF_COORD structure of type LOLA (in Degrees).
!
!  -1.2- Specifics functions : 
!
!    These functions are only used in Polar Stereographic or Lambert projection
!    type. Depending the type of arguments (arrays or not) the generic caller-
!    name defined by interface selects the good one (suffixed by _V for arrays
!     or _S for scalars).
!    All of these functions are prefixed by STPL_; they use P_PJ structure of
!    type PARAM_PROJ (the most important of this package) that defines the 
!    parameters of the projection depending the reference point, see below.
!
!->type (RTETA) function STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,PI) result (PT_RTETA)
!
!->type (LOLA)  function STLP_RTETA_TO_LATLON(PT_RTETA,P_PJ,PI) result (PT_COORD)
!
!->type (XY)    function STLP_RTETA_TO_XY(PT_RTETA,P_PJ)        result (PT_XY)
!
!->type (RTETA) function STLP_XY_TO_RTETA(PT_XY,P_PJ,PI)        result (PT_RTETA)
!
!     These functions convert coordinates from LAT-LON (in Radians) to R-THETA
!     (in meters, radians) and from R-THETA to XY (in meters) and reverse. PT_???
!     are structures or arrays of structures. PT_XY coordinates are referenced by
!     STD (standard) origin that is projection of pole, the X axis is West to
!     East, the Y axis is South to North. PT_RTETA coordinates are referenced by
!     STD (standard) origin that is projection of pole, R is the distance to it,
!     TETA is angle with reference point longitude (negative in clockwise).
!            Remark -> PT_XY and PT_RTETA are on projection plane !
!
!  -1.3- Generics functions :
!
!    These functions are standards for all types of projections (M,L,S). the most
!    important is :
!
!->type (PARAM_PROJ) function REF_DATAS (REF_COORD,PI,RA) result (P_P) 
!
!      It defines a P_P structure of type PARAM_PROJ that creates all the
!    parameters needs by all specifics and generics functions : this structure
!    defines the type of projection depending the reference point coordinates
!    (in Degrees, inside you have the reference point coordinates in Radians).
!      For all others functions, the generic caller-name selects the good one
!    (suffixed by _V for arrays or _S for scalars) depending the type of 
!    arguments (arrays or not). they are three classes of functions :
!
!    a) changing origin of XY type of coordinates :
!
!     In Mercator projection the YX origin is the reference point, because 
!     projection of pole is non sense. 
!
!->type (XY) function XY_NEW_TO_STD_ORIGIN(NEW_ORIGIN_COORD,PT_XY_IN_NEW_ORIGIN,
!  P_PJ,PI) result (PT_XY_IN_STD_ORIGIN) 
!
!     This function changes coordinates PT_XY_IN_NEW_ORIGIN (may be an array)
!     relative to NEW_ORIGIN_COORD (in Degrees) to STD origin (depending of 
!     projection).
!
!->type (XY) function XY_STD_TO_NEW_ORIGIN(NEW_ORIGIN_COORD,PT_XY_IN_STD_ORIGIN,
!  P_PJ,PI) result (PT_XY_IN_NEW_ORIGIN)
!
!     This function changes coordinates PT_XY_IN_STD_ORIGIN (may be an array)
!     relative to STD origin (depending of projection) to NEW_ORIGIN_COORD 
!     (in Degrees).
!
!            Remark -> To pass PT_XY_IN_OLD_ORIGIN to PT_XY_IN_NEW_ORIGIN, you
!                      can do (or create your own function) :
!       PT_XY_IN_NEW_ORIGIN =                                                   &
!           XY_STD_TO_NEW_ORIGIN(NEW_ORIGIN_COORD,                              &
!           XY_NEW_TO_STD_ORIGIN(OLD_ORIGIN_COORD,PT_XY_IN_OLD_ORIGIN,P_PJ,PI), &
!                                                 P_PJ,PI)  
!
!    b) converting LAT-LON coordinates in XY and reverse :
!
!->type (XY)   function LATLON_TO_XY(PT_COORD,P_PJ,PI) result (PT_XY)
!
!->type (LOLA) function XY_TO_LATLON(PT_XY,P_PJ,PI)    result (PT_COORD)
!
!     These functions convert coordinates from LAT-LON (in Radians) to XY (in
!     meters) and reverse. PT_??? are structures or arrays of structures. PT_XY
!     coordinates are referenced by STD (standard) origin that is projection of
!     pole, for Lambert or Polar Stereographic projection or reference point for
!     Mercator; the X axis is West to East, the Y axis is South to North.
!            Remark -> PT_XY is on projection plane !
!
!    c) Map Factor,  projection of Geographical North : 
!
!->real function MAP_FACTOR(PT_COORD,P_PJ,PI,RA)
!
!     Compute Map Factor for PT_COORD (in Radians) (array of) structure of type
!     LOLA depending type of projection.
!
!->type (PGN) function GN(PT_COORD,P_PJ)  
!
!     Compute Projection of Geographical North unit vector on XY for PT_COORD (in
!     Radians) (array of) structure of type LOLA depending type of projection.
!     
! -2- Decription of Subroutine :       
!
!  Subroutine MAKDO (make domain) use CENTER point of the Domain as the Origin 
!  of XY points.
!
!->subroutine MAKDO(REF_COORD,CENTER_COORD,PDEL,NB_PTS,GRID_COORD,GRID_MF,
!  GRID_PGN,GRID_INFO,ERR_CODE,AUTO_STOP,PI,RA)
!
!     This subroutine creates a grid domain usefull datas depending projection.
!     It makes validations tests, using functions of this package computes 
!     outputs.
!     The X and Y points are computed from the center in a 2 dimensional array
!     GRID_XY_C structure of type XY
!     To pass 2 dimensional arrays to one dimensional in functions we must 
!     use the pack F90 function and unpack for the reverse because all the
!     functions are defined in interfaces.
!
!     - Inputs-Outputs :
!       REF_COORD, CENTER_COORD : in Degrees in input, in Radians in output
!                                 type LOLA
!                                 defining Reference coordinates for the
!                                 projection and center coordinates of domain.
!     - Inputs :
!       PDEL                    : resolution in meters of the grid in projection
!                                 plane.
!                                 type DELTA
!       NB_PTS :                : number of points on X and Y
!                                 type NBPTS
!     - Optionals Inputs :
!       PI, RA                  : Pi and Raduis of Earth
!                                 type real
!       AUTO_STOP               : specify if ERROR stops the program (default)
!                                 or return ERR_CODE to caller
!                                 type logical
!     - Outputs :
!       ERR_CODE                : error code returned
!                                 type ERROR
!       GRID_INFO               : informations on grid domain (projections, 
!                                 reference point, center, corners, map factors)
!                                 type DOMI
!       GRID_COORD              : grid coordinates LAT [-90.0,90.0] in Radian
!                                                  LON [0.0,360.0[ in Radians
!                                 array dim = 2 : NB_PTS%ONX,NB_PTS%ONY
!                                 type LOLA
!       GRID_MF                 : grid map factor
!                                 array dim = 2 : NB_PTS%ONX,NB_PTS%ONY
!                                 type real
!       GRID_PGN                : projection of Geographical North unit vector 
!                                 on X and Y
!                                 array dim = 2 : NB_PTS%ONX,NB_PTS%ONY 
!                                 type PGN
!
!            Remark -> the EBETA parameter in old EGGX is fully automatic
!                      for Lambert and Polar Stereographic : it depends only
!                      of reference longitude. In mercator, it has non sense
!                      because alls meridians are parallels to reference
!                      longitude.  
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Author : Jean-Daniel GRIL , CNRM/GMAP/EXT , March 28 2002
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!
! ******************* Definition of parameters **********************************
!
!     Include Kinds
!     -------------
!
#ifndef DEBUG
! force no print info in makdo by default
#define _DEFP_ .FALSE.
#else
! force print info in makdo by default
#define _DEFP_ .TRUE.
#endif
#ifndef CLASSIC
#include "tsmbkind.h"
! Kinds def for operational : needs tsmbkind.h and PARKIND1.f90 files
#define FLOAT(a) REAL(a,KIND=JPRB)
#define _IZERO_ 0_JPIM
#define _IONE_ 1_JPIM
#define _ITWO_ 2_JPIM
#define _ITHREE_ 3_JPIM
#define _IFOUR_ 4_JPIM
#define _IFIVE_ 5_JPIM
#define _ISIX_ 6_JPIM
#define _ISEVEN_ 7_JPIM
#define _IEIGHT_ 8_JPIM
!
#define _THREE_ 3.0_JPRB
#define _FOUR_ 4.0_JPRB
#define _PIDG_ 180.0_JPRB
#define _90DG_ 90.0_JPRB
#define _70DG_ 70.0_JPRB
#define _20DG_ 20.0_JPRB
#define _REAR_ 6371229._JPRB
#else
! Kinds def for classic Fortran (no file needed)
#define FLOAT(a) REAL(a)
#define INTEGER_M INTEGER
#define REAL_B REAL
#define _IZERO_ 0
#define _IONE_ 1
#define _ITWO_ 2
#define _ITHREE_ 3
#define _IFOUR_ 4
#define _IFIVE_ 5
#define _ISIX_ 6
#define _ISEVEN_ 7
#define _IEIGHT_ 8
!
#define _HALF_ 0.5
#define _ZERO_ 0.0
#define _ONE_ 1.0
#define _TWO_ 2.0
#define _THREE_ 3.0
#define _FOUR_ 4.0
#define _PIDG_ 180.0
#define _90DG_ 90.0
#define _70DG_ 70.0
#define _20DG_ 20.0
#define _REAR_ 6371229.
#endif
!
! ******************* Loading module ********************************************
!
  USE EGGANGLES
!
  IMPLICIT NONE
!
!     Physics constant
!     ----------------
!
  REAL_B, PARAMETER, PUBLIC                                           :: R_EARTH = _REAR_
!
! ******************* Definition of type ****************************************
!
  TYPE ERROR  
     INTEGER_M                :: NUM
     CHARACTER(LEN=100)       :: TXT
  END TYPE ERROR

  TYPE PGN
     REAL_B                   :: ONX, ONY
  END TYPE PGN

  TYPE NBPTS
     INTEGER_M                :: ONX, ONY
  END TYPE NBPTS

  TYPE DELTA
     REAL_B                   :: ONX, ONY
  END TYPE DELTA

  TYPE RTETA
     REAL_B                   :: R, TETA
  END TYPE RTETA

  TYPE XY
     REAL_B                   :: X, Y
  END TYPE XY

  TYPE PARAM_PROJ
     TYPE (LOLA)              :: REF_PT
     REAL_B                   :: KL, R_EQUATEUR, POLE
     CHARACTER(LEN=1)         :: TYPE_PJ
  END TYPE PARAM_PROJ

  TYPE DOMI
     TYPE (NBPTS)             :: G_SIZE
     TYPE (LOLA)              :: CT_COORD, RF_COORD, SW_COORD, SE_COORD, NE_COORD, NW_COORD
     REAL_B                   :: MF_CT, MF_RF, MF_SW, MF_SE, MF_NE, MF_NW
     TYPE (PARAM_PROJ)        :: INFO_PROJ
  END TYPE DOMI
!
! ******************* Definition of Interface ***********************************
! 
  INTERFACE INFO_PRINT
     MODULE PROCEDURE INFO_PP_PRINT, INFO_DOMI_PRINT
  END INTERFACE
  
  INTERFACE XY_NEW_TO_STD_ORIGIN
     MODULE PROCEDURE XY_NEW_TO_STD_ORIGIN_V, XY_NEW_TO_STD_ORIGIN_S
  END INTERFACE

  INTERFACE XY_STD_TO_NEW_ORIGIN
     MODULE PROCEDURE XY_STD_TO_NEW_ORIGIN_V, XY_STD_TO_NEW_ORIGIN_S 
  END INTERFACE

  INTERFACE STPL_LATLON_TO_RTETA
     MODULE PROCEDURE STPL_LATLON_TO_RTETA_V, STPL_LATLON_TO_RTETA_S
  END INTERFACE

  INTERFACE STLP_RTETA_TO_XY
     MODULE PROCEDURE STLP_RTETA_TO_XY_V, STLP_RTETA_TO_XY_S 
  END INTERFACE

  INTERFACE STLP_XY_TO_RTETA
     MODULE PROCEDURE STLP_XY_TO_RTETA_V, STLP_XY_TO_RTETA_S 
  END INTERFACE

  INTERFACE STLP_RTETA_TO_LATLON
     MODULE PROCEDURE STLP_RTETA_TO_LATLON_V, STLP_RTETA_TO_LATLON_S
  END INTERFACE

  INTERFACE LATLON_TO_XY
     MODULE PROCEDURE LATLON_TO_XY_V, LATLON_TO_XY_S
  END INTERFACE

  INTERFACE XY_TO_LATLON
     MODULE PROCEDURE XY_TO_LATLON_V, XY_TO_LATLON_S
  END INTERFACE

  INTERFACE MAP_FACTOR
     MODULE PROCEDURE MAP_FACTOR_V, MAP_FACTOR_S
  END INTERFACE

  INTERFACE GN
     MODULE PROCEDURE GN_V, GN_S
  END INTERFACE

CONTAINS
!
! =================== FUNCTIONS =================================================
!
! ******************* Independants functions ************************************
!
! -------------------------------------------------------------------------------
  SUBROUTINE INFO_DOMI_PRINT(G_INFO,KOUT,PI)
    TYPE (DOMI), INTENT(IN)                                           :: G_INFO
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: KOUT 
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI  
    INTEGER_M                                     :: TKOUT

    IF (PRESENT(KOUT))THEN
       TKOUT = KOUT
    ELSE
       TKOUT = _ISIX_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    CALL INFO_PRINT(G_INFO%INFO_PROJ,TKOUT,TPI)
    WRITE(TKOUT,*) "============================================================="
    WRITE(TKOUT,*) "===   Informations about Domain Information Structure    ===="
    WRITE(TKOUT,*) "============================================================="    
    WRITE(TKOUT,*) 
    WRITE(TKOUT,*) "  -Size of Domain (in points) :"
    WRITE(TKOUT,'(13X,A7,10X,A7)') " On X  "," On Y  " 
    WRITE(TKOUT,'(13X,I7,10X,I7)') G_INFO%G_SIZE%ONX,G_INFO%G_SIZE%ONY
    WRITE(TKOUT,*) "  -Most important points informations :"
    WRITE(TKOUT,'(1X,A7,1X,"|",1X,A9,1X,"|",1X,A8,1X,"|",1X,A16)') &
         " Points ","Longitude","Latitude","   Map Factor   " 
    WRITE(TKOUT,'(A47)') "------------------------------------------------"
    WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
         "Center ",G_INFO%CT_COORD%LON,G_INFO%CT_COORD%LAT,G_INFO%MF_CT
    WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
         "Refer. ",G_INFO%RF_COORD%LON,G_INFO%RF_COORD%LAT,G_INFO%MF_RF
    WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
         "S.West ",G_INFO%SW_COORD%LON,G_INFO%SW_COORD%LAT,G_INFO%MF_SW
    WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
         "S.East ",G_INFO%SE_COORD%LON,G_INFO%SE_COORD%LAT,G_INFO%MF_SE
    WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
         "N.East ",G_INFO%NE_COORD%LON,G_INFO%NE_COORD%LAT,G_INFO%MF_NE
    WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
         "N.West ",G_INFO%NW_COORD%LON,G_INFO%NW_COORD%LAT,G_INFO%MF_NW
    WRITE(TKOUT,*) "============================================================="   
  END SUBROUTINE INFO_DOMI_PRINT
! -------------------------------------------------------------------------------
  SUBROUTINE INFO_PP_PRINT(P_P,KOUT,PI)
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_P
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: KOUT 
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI, DTR    
    INTEGER_M                                     :: TKOUT

    IF (PRESENT(KOUT))THEN
       TKOUT = KOUT
    ELSE
       TKOUT = _ISIX_
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    DTR = TPI/_PIDG_
    WRITE(TKOUT,*) "============================================================="
    WRITE(TKOUT,*) "===  Informations about Parameters Projection Structure  ===="
    WRITE(TKOUT,*) "============================================================="
    WRITE(TKOUT,*) 
    WRITE(TKOUT,*) "  -Reference Point Coordinates :"
    WRITE(TKOUT,'(13X,A7,10X,A7)') "Degrees","Radians"
    WRITE(TKOUT,'(1X,"Longitude : ",F7.2,5X,G16.10)') P_P%REF_PT%LON/DTR,P_P%REF_PT%LON
    WRITE(TKOUT,'(1X,"Latitude  : ",F7.2,5X,G16.10)') P_P%REF_PT%LAT/DTR,P_P%REF_PT%LAT
    WRITE(TKOUT,*) "  -Projection Characteristics  :"
    WRITE(TKOUT,'(13X,A16,5X,A18)') "   ERPK or KL   ","Type of Projection"
    WRITE(TKOUT,'(13X,G16.10,13X,A1)') P_P%KL,P_P%TYPE_PJ
    IF (P_P%TYPE_PJ == "M") THEN
       WRITE(TKOUT,*) "  -Rayon of Earth (in meters) :"
    ELSE
       WRITE(TKOUT,*) "  -Distance between Equator and Pole of projection on" 
       WRITE(TKOUT,*) "   projection plane (in meters) :"
    ENDIF
    WRITE(TKOUT,'(13X,G16.10)') P_P%R_EQUATEUR
    WRITE(TKOUT,*) "  -Pole of projection (-1.0 for South, 1.0 for North, 0.0 for"
    WRITE(TKOUT,*) "   Mercator projection : no sense) :"
    WRITE(TKOUT,'(13X,F4.1)') P_P%POLE   
    WRITE(TKOUT,*) "============================================================="   
  END SUBROUTINE INFO_PP_PRINT
! -------------------------------------------------------------------------------
  LOGICAL FUNCTION RETURN_PRINT(CODE_ERR,NUM_TEST,AUTO_STOP,KOUT)
    CHARACTER(LEN=36), PARAMETER                                      :: FMT = '(A25,I4," ; test number = ",I3,A100)'
    TYPE (ERROR), INTENT(IN)                                          :: CODE_ERR
    INTEGER_M, INTENT(IN)                                             :: NUM_TEST
    LOGICAL, INTENT(IN), OPTIONAL                                     :: AUTO_STOP
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: KOUT 
    
    CHARACTER(LEN=25)                             :: ADD_TEXT
    LOGICAL                                       :: TAS
    INTEGER_M                                     :: TKOUT

    IF (PRESENT(KOUT))THEN
       TKOUT = KOUT
    ELSE
       TKOUT = _ISIX_
    END IF
    IF (PRESENT(AUTO_STOP))THEN
       TAS = AUTO_STOP
    ELSE
       TAS = .TRUE.
    END IF
    SELECT CASE (CODE_ERR%NUM)
      CASE(:-_IONE_) ; ADD_TEXT = 'ERROR   : return value = '
      CASE(_IZERO_)  ; ADD_TEXT = 'OK      : return value = '
      CASE(_IONE_)   ; ADD_TEXT = 'INFO    : return value = '
      CASE(_ITWO_:)  ; ADD_TEXT = 'WARNING : return value = '
    END SELECT
    IF (CODE_ERR%NUM < _IZERO_) WRITE (TKOUT,*) "Subroutine last status when aborted : " 
    WRITE (TKOUT,FMT) ADD_TEXT,CODE_ERR%NUM,NUM_TEST,CODE_ERR%TXT      
    IF (CODE_ERR%NUM < _IZERO_) THEN  
       IF (TAS) THEN
          STOP
       ELSE
          RETURN_PRINT = .TRUE.
       END IF
    ELSE
       RETURN_PRINT = .FALSE.
    ENDIF 
  END FUNCTION RETURN_PRINT
! -------------------------------------------------------------------------------
  FUNCTION TYPE_PROJ(REF_COORD)
    ! REF_COORD in Degrees
    TYPE (LOLA), INTENT(IN)                                           :: REF_COORD
    CHARACTER(LEN=1)                                                  :: TYPE_PROJ

    IF (REF_COORD%LAT == _ZERO_) THEN
       TYPE_PROJ = "M"
    ELSE IF (ABS(REF_COORD%LAT) == _90DG_) THEN
       TYPE_PROJ = "S"
    ELSE
       TYPE_PROJ = "L"
    END IF
  END FUNCTION TYPE_PROJ 
! -------------------------------------------------------------------------------
  REAL_B FUNCTION POLE_IS (REF_COORD)
    ! REF_COORD in Degrees
    TYPE (LOLA), INTENT(IN)                                           :: REF_COORD

    IF (REF_COORD%LAT == _ZERO_) THEN
       POLE_IS = _ZERO_
    ELSE
       POLE_IS = SIGN(_ONE_,REF_COORD%LAT)
    END IF
  END FUNCTION POLE_IS
! -------------------------------------------------------------------------------
!  
! ******************* Specifics functions ***************************************
!
! STPL : STEREOGRAPHIQUE POLAIRE / LAMBERT MODE FONCTIONS 
! Transform LAT-LON to R-TETA, R-TETA to XY in STD Origin and reverse (-+R)
! -------------------------------------------------------------------------------
  TYPE (RTETA) FUNCTION STPL_LATLON_TO_RTETA_S(PT_COORD,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_COORD in Radians
    TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    PT_RTETA%R    = P_PJ%R_EQUATEUR*((TAN((TPI/_FOUR_)-((P_PJ%POLE*PT_COORD%LAT)/_TWO_)))**(P_PJ%KL))
    PT_RTETA%TETA = P_PJ%KL*(PT_COORD%LON-P_PJ%REF_PT%LON)
  END FUNCTION STPL_LATLON_TO_RTETA_S
! -------------------------------------------------------------------------------
  TYPE (XY) FUNCTION STLP_RTETA_TO_XY_S(PT_RTETA,P_PJ) RESULT (PT_XY)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
    TYPE (RTETA), INTENT(IN)                                          :: PT_RTETA
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ

    PT_XY%X = PT_RTETA%R*SIN(PT_RTETA%TETA)
    PT_XY%Y = -P_PJ%POLE*PT_RTETA%R*COS(PT_RTETA%TETA)
  END FUNCTION STLP_RTETA_TO_XY_S
! -------------------------------------------------------------------------------
  TYPE (RTETA) FUNCTION STLP_XY_TO_RTETA_S(PT_XY,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
    TYPE (XY), INTENT(IN)                                             :: PT_XY
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI,TATNG

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    PT_RTETA%R    = SQRT((PT_XY%X*PT_XY%X)+(PT_XY%Y*PT_XY%Y))
    IF (PT_XY%Y == _ZERO_) THEN
       IF (PT_XY%X == _ZERO_) THEN
          TATNG = TPI
       ELSE
          TATNG = SIGN(TPI/_TWO_,-P_PJ%POLE*PT_XY%X)
       END IF
    ELSE
       TATNG = ATAN(-P_PJ%POLE*(PT_XY%X/PT_XY%Y))
    END IF
    PT_RTETA%TETA = TPI*SIGN(_ONE_,PT_XY%X)*(SIGN(_HALF_,P_PJ%POLE*PT_XY%Y)+_HALF_)+TATNG
    ! This term   : <-------------------------------------------------------------> modifies the value of atan() according 
    ! the square defined by :  y<0 => 0 ; x>0 and y>0 => pi ; x<0 and y>0 => -pi
  END FUNCTION STLP_XY_TO_RTETA_S
! -------------------------------------------------------------------------------
  TYPE (LOLA) FUNCTION STLP_RTETA_TO_LATLON_S(PT_RTETA,P_PJ,PI) RESULT (PT_COORD)
    ! PT_COORD in Radians
    TYPE (RTETA), INTENT(IN)                                          :: PT_RTETA
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    PT_COORD%LON = P_PJ%REF_PT%LON + PT_RTETA%TETA/P_PJ%KL
    PT_COORD%LAT = P_PJ%POLE*((TPI/_TWO_)-_TWO_*ATAN((PT_RTETA%R/P_PJ%R_EQUATEUR)**(_ONE_/P_PJ%KL)))
  END FUNCTION STLP_RTETA_TO_LATLON_S
! -------------------------------------------------------------------------------
  FUNCTION STPL_LATLON_TO_RTETA_V(PT_COORD,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_COORD in Radians
    TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (RTETA), DIMENSION(SIZE(PT_COORD))                           :: PT_RTETA

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    PT_RTETA(:)%R    = P_PJ%R_EQUATEUR*((TAN((TPI/_FOUR_)-((P_PJ%POLE*PT_COORD(:)%LAT)/_TWO_)))**(P_PJ%KL))
    PT_RTETA(:)%TETA = P_PJ%KL*(PT_COORD(:)%LON-P_PJ%REF_PT%LON)
  END FUNCTION STPL_LATLON_TO_RTETA_V
! -------------------------------------------------------------------------------
  FUNCTION STLP_RTETA_TO_XY_V(PT_RTETA,P_PJ) RESULT (PT_XY)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
    TYPE (RTETA), DIMENSION(:), INTENT(IN)                            :: PT_RTETA
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    TYPE (XY), DIMENSION(SIZE(PT_RTETA))                              :: PT_XY

    PT_XY(:)%X = PT_RTETA(:)%R*SIN(PT_RTETA(:)%TETA)
    PT_XY(:)%Y = -P_PJ%POLE*PT_RTETA(:)%R*COS(PT_RTETA(:)%TETA)
  END FUNCTION STLP_RTETA_TO_XY_V
! -------------------------------------------------------------------------------
  FUNCTION STLP_XY_TO_RTETA_V(PT_XY,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
    TYPE (XY), DIMENSION(:), INTENT(IN)                               :: PT_XY
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (RTETA), DIMENSION(SIZE(PT_XY))                              :: PT_RTETA
    
    REAL_B                                        :: TPI
    REAL_B, DIMENSION(SIZE(PT_XY))                :: TATNG   

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    PT_RTETA(:)%R    = SQRT((PT_XY(:)%X*PT_XY(:)%X)+(PT_XY(:)%Y*PT_XY(:)%Y))
    WHERE (PT_XY(:)%Y == _ZERO_)
       WHERE (PT_XY(:)%X == _ZERO_)
          TATNG = TPI
       ELSEWHERE
          TATNG = SIGN(TPI/_TWO_,-P_PJ%POLE*PT_XY(:)%X)
       END WHERE
    ELSEWHERE
       TATNG = ATAN(-P_PJ%POLE*(PT_XY(:)%X/PT_XY(:)%Y))
    END WHERE
    PT_RTETA(:)%TETA = TPI*SIGN(_ONE_,PT_XY(:)%X)*(SIGN(_HALF_,P_PJ%POLE*PT_XY(:)%Y)+_HALF_)+TATNG(:)
    ! This term      : <-------------------------------------------------------------------> modifies the value of atan() according 
    ! the square defined by :  y<0 => 0 ; x>0 and y>0 => pi ; x<0 and y>0 => -pi
  END FUNCTION STLP_XY_TO_RTETA_V
! -------------------------------------------------------------------------------
  FUNCTION STLP_RTETA_TO_LATLON_V(PT_RTETA,P_PJ,PI) RESULT (PT_COORD)
    ! PT_COORD in Radians
    TYPE (RTETA), DIMENSION(:), INTENT(IN)                            :: PT_RTETA
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (LOLA), DIMENSION(SIZE(PT_RTETA))                            :: PT_COORD

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    PT_COORD(:)%LON = P_PJ%REF_PT%LON + PT_RTETA(:)%TETA/P_PJ%KL
    PT_COORD(:)%LAT = P_PJ%POLE*((TPI/_TWO_)-_TWO_*ATAN((PT_RTETA(:)%R/P_PJ%R_EQUATEUR)**(_ONE_/P_PJ%KL)))
  END FUNCTION STLP_RTETA_TO_LATLON_V
! -------------------------------------------------------------------------------
!
! ******************* Generics functions ****************************************
!
! Creation of Structure Definition projection type (-+D)
! -------------------------------------------------------------------------------
  TYPE (PARAM_PROJ) FUNCTION REF_DATAS (REF_COORD,PI,RA) RESULT (P_P)
    ! REF_COORD in -+Degrees
    TYPE (LOLA), INTENT(IN)                                           :: REF_COORD
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI, RA

    REAL_B                                        :: RT, TPI, DTR

    IF (PRESENT(RA))THEN
       RT = RA
    ELSE
       RT = R_EARTH
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    DTR = TPI/_PIDG_
    ! P_P%REF in -+Radians
    P_P%REF_PT%LON  = REF_COORD%LON*DTR
    P_P%REF_PT%LAT  = REF_COORD%LAT*DTR  
    P_P%POLE        = POLE_IS(REF_COORD)
    P_P%TYPE_PJ     = TYPE_PROJ(REF_COORD)
    P_P%KL          = P_P%POLE*SIN(P_P%REF_PT%LAT)
    IF (P_P%KL /= _ZERO_) THEN
       P_P%R_EQUATEUR = RT*((COS(P_P%REF_PT%LAT))**(_ONE_-P_P%KL))*(((_ONE_+P_P%KL)**P_P%KL)/P_P%KL)
    ELSE 
       P_P%R_EQUATEUR = RT
    END IF
  END FUNCTION REF_DATAS
! -------------------------------------------------------------------------------  
! Change of origine between STD and NEW and reverse (-+D) 
! -------------------------------------------------------------------------------
  TYPE (XY) FUNCTION XY_NEW_TO_STD_ORIGIN_S(NEW_ORIGIN_COORD,PT_XY_IN_NEW_ORIGIN,P_PJ,PI) RESULT (PT_XY_IN_STD_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
    TYPE (LOLA), INTENT(IN)                                           :: NEW_ORIGIN_COORD
    TYPE (XY), INTENT(IN)                                             :: PT_XY_IN_NEW_ORIGIN
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI, DTR
    TYPE (LOLA)                                   :: N_O_COORD
    TYPE (XY)                                     :: N_O_PT_XY

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    DTR = TPI/_PIDG_
    N_O_COORD%LON         = NEW_ORIGIN_COORD%LON*DTR
    N_O_COORD%LAT         = NEW_ORIGIN_COORD%LAT*DTR
    N_O_PT_XY             = LATLON_TO_XY(N_O_COORD,P_PJ,PI)  
    PT_XY_IN_STD_ORIGIN%X = PT_XY_IN_NEW_ORIGIN%X+N_O_PT_XY%X
    PT_XY_IN_STD_ORIGIN%Y = PT_XY_IN_NEW_ORIGIN%Y+N_O_PT_XY%Y    
  END FUNCTION XY_NEW_TO_STD_ORIGIN_S
! -------------------------------------------------------------------------------
  TYPE (XY) FUNCTION XY_STD_TO_NEW_ORIGIN_S(NEW_ORIGIN_COORD,PT_XY_IN_STD_ORIGIN,P_PJ,PI) RESULT (PT_XY_IN_NEW_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
    TYPE (LOLA), INTENT(IN)                                           :: NEW_ORIGIN_COORD
    TYPE (XY), INTENT(IN)                                             :: PT_XY_IN_STD_ORIGIN
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI, DTR
    TYPE (LOLA)                                   :: N_O_COORD
    TYPE (XY)                                     :: N_O_PT_XY

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    DTR = TPI/_PIDG_
    N_O_COORD%LON         = NEW_ORIGIN_COORD%LON*DTR
    N_O_COORD%LAT         = NEW_ORIGIN_COORD%LAT*DTR
    N_O_PT_XY             = LATLON_TO_XY(N_O_COORD,P_PJ,PI)
    PT_XY_IN_NEW_ORIGIN%X = PT_XY_IN_STD_ORIGIN%X-N_O_PT_XY%X
    PT_XY_IN_NEW_ORIGIN%Y = PT_XY_IN_STD_ORIGIN%Y-N_O_PT_XY%Y
  END FUNCTION XY_STD_TO_NEW_ORIGIN_S
! -------------------------------------------------------------------------------
  FUNCTION XY_NEW_TO_STD_ORIGIN_V(NEW_ORIGIN_COORD,PT_XY_IN_NEW_ORIGIN,P_PJ,PI) RESULT (PT_XY_IN_STD_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
    TYPE (LOLA), INTENT(IN)                                           :: NEW_ORIGIN_COORD
    TYPE (XY), DIMENSION(:), INTENT(IN)                               :: PT_XY_IN_NEW_ORIGIN
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ  
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (XY), DIMENSION(SIZE(PT_XY_IN_NEW_ORIGIN))                   :: PT_XY_IN_STD_ORIGIN 

    REAL_B                                        :: TPI, DTR
    TYPE (LOLA)                                   :: N_O_COORD
    TYPE (XY)                                     :: N_O_PT_XY

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    DTR = TPI/_PIDG_

    N_O_COORD%LON            = NEW_ORIGIN_COORD%LON*DTR
    N_O_COORD%LAT            = NEW_ORIGIN_COORD%LAT*DTR
    N_O_PT_XY                = LATLON_TO_XY(N_O_COORD,P_PJ,PI) 
    PT_XY_IN_STD_ORIGIN(:)%X = PT_XY_IN_NEW_ORIGIN(:)%X+N_O_PT_XY%X
    PT_XY_IN_STD_ORIGIN(:)%Y = PT_XY_IN_NEW_ORIGIN(:)%Y+N_O_PT_XY%Y    
  END FUNCTION XY_NEW_TO_STD_ORIGIN_V
! -------------------------------------------------------------------------------
  FUNCTION XY_STD_TO_NEW_ORIGIN_V(NEW_ORIGIN_COORD,PT_XY_IN_STD_ORIGIN,P_PJ,PI) RESULT (PT_XY_IN_NEW_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
    TYPE (LOLA), INTENT(IN)                                           :: NEW_ORIGIN_COORD
    TYPE (XY), DIMENSION(:), INTENT(IN)                               :: PT_XY_IN_STD_ORIGIN
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (XY), DIMENSION(SIZE(PT_XY_IN_STD_ORIGIN))                   :: PT_XY_IN_NEW_ORIGIN

    REAL_B                                        :: TPI, DTR
    TYPE (LOLA)                                   :: N_O_COORD
    TYPE (XY)                                     :: N_O_PT_XY

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    DTR = TPI/_PIDG_
    N_O_COORD%LON            = NEW_ORIGIN_COORD%LON*DTR
    N_O_COORD%LAT            = NEW_ORIGIN_COORD%LAT*DTR
    N_O_PT_XY                = LATLON_TO_XY(N_O_COORD,P_PJ,PI)
    PT_XY_IN_NEW_ORIGIN(:)%X = PT_XY_IN_STD_ORIGIN(:)%X-N_O_PT_XY%X
    PT_XY_IN_NEW_ORIGIN(:)%Y = PT_XY_IN_STD_ORIGIN(:)%Y-N_O_PT_XY%Y
  END FUNCTION XY_STD_TO_NEW_ORIGIN_V
! -------------------------------------------------------------------------------  
! Coordinates transforms between XY in STD Origin and LAT-LON (-+R)
! -------------------------------------------------------------------------------
  TYPE (XY) FUNCTION LATLON_TO_XY_S(PT_COORD,P_PJ,PI) RESULT (PT_XY)
    ! PT_COORD in -+Radians
    ! PT_XY in STD Origin 
    TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (P_PJ%TYPE_PJ /= "M") THEN
       PT_XY   = STLP_RTETA_TO_XY(STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI),P_PJ)
    ELSE
       PT_XY%X = (PT_COORD%LON-P_PJ%REF_PT%LON)*P_PJ%R_EQUATEUR
       PT_XY%Y = -P_PJ%R_EQUATEUR*LOG(TAN((TPI/_FOUR_)-(PT_COORD%LAT/_TWO_)))
    ENDIF
  END FUNCTION LATLON_TO_XY_S
! -------------------------------------------------------------------------------
  TYPE (LOLA) FUNCTION XY_TO_LATLON_S(PT_XY,P_PJ,PI) RESULT (PT_COORD)
    ! PT_XY in STD Origin 
    ! PT_COORD in -+Radians??
    TYPE (XY), INTENT(IN)                                             :: PT_XY
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (P_PJ%TYPE_PJ /= "M") THEN
       PT_COORD     = STLP_RTETA_TO_LATLON(STLP_XY_TO_RTETA(PT_XY,P_PJ,TPI),P_PJ,TPI)
    ELSE
       PT_COORD%LON = P_PJ%REF_PT%LON+(PT_XY%X/P_PJ%R_EQUATEUR)
       PT_COORD%LAT = (TPI/_TWO_)-_TWO_*ATAN(EXP(-(PT_XY%Y/P_PJ%R_EQUATEUR))) 
    END IF
  END FUNCTION XY_TO_LATLON_S
! -------------------------------------------------------------------------------
  FUNCTION LATLON_TO_XY_V(PT_COORD,P_PJ,PI) RESULT (PT_XY)
    ! PT_COORD in -+Radians
    ! PT_XY in STD Origin 
    TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (XY), DIMENSION(SIZE(PT_COORD))                              :: PT_XY

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (P_PJ%TYPE_PJ /= "M") THEN
       PT_XY      = STLP_RTETA_TO_XY(STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI),P_PJ)
    ELSE
       PT_XY(:)%X = (PT_COORD(:)%LON-P_PJ%REF_PT%LON)*P_PJ%R_EQUATEUR
       PT_XY(:)%Y = -P_PJ%R_EQUATEUR*LOG(TAN((TPI/_FOUR_)-(PT_COORD(:)%LAT/_TWO_)))
    ENDIF
  END FUNCTION LATLON_TO_XY_V
! -------------------------------------------------------------------------------
  FUNCTION XY_TO_LATLON_V(PT_XY,P_PJ,PI) RESULT (PT_COORD)
    ! PT_XY in STD Origin 
    ! PT_COORD in -+Radians??
    TYPE (XY), DIMENSION(:), INTENT(IN)                               :: PT_XY
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI
    TYPE (LOLA), DIMENSION(SIZE(PT_XY))                               :: PT_COORD

    REAL_B                                        :: TPI

    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    IF (P_PJ%TYPE_PJ /= "M") THEN
       PT_COORD        = STLP_RTETA_TO_LATLON(STLP_XY_TO_RTETA(PT_XY,P_PJ,TPI),P_PJ,TPI)
    ELSE
       PT_COORD(:)%LON = P_PJ%REF_PT%LON+(PT_XY(:)%X/P_PJ%R_EQUATEUR)
       PT_COORD(:)%LAT = (TPI/_TWO_)-_TWO_*ATAN(EXP(-(PT_XY(:)%Y/P_PJ%R_EQUATEUR))) 
    END IF
  END FUNCTION XY_TO_LATLON_V
! -------------------------------------------------------------------------------  
! Functions MAP_FACTOR and GN 
! -------------------------------------------------------------------------------
  REAL_B FUNCTION MAP_FACTOR_S(PT_COORD,P_PJ,PI,RA)
    ! PT_COORD in -+Radians??
    TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: RA, PI

    REAL_B                                        :: RT, TPI 
    TYPE (RTETA)                                  :: PT_RTETA

    IF (PRESENT(RA))THEN
       RT = RA
    ELSE
       RT = R_EARTH
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    SELECT CASE(P_PJ%TYPE_PJ)
      CASE('M') ; MAP_FACTOR_S = _ONE_/(COS(PT_COORD%LAT))
      CASE('S') ; MAP_FACTOR_S = _TWO_/(_ONE_+P_PJ%POLE*SIN(PT_COORD%LAT))
      CASE('L') ; PT_RTETA     = STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI)
                  MAP_FACTOR_S = (P_PJ%KL*PT_RTETA%R)/(RT*COS(PT_COORD%LAT))
    END SELECT
  END FUNCTION MAP_FACTOR_S
! -------------------------------------------------------------------------------
  FUNCTION MAP_FACTOR_V(PT_COORD,P_PJ,PI,RA)
    ! PT_COORD in -+Radians??
    TYPE (LOLA), DIMENSION(:),  INTENT(IN)                            :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    REAL_B, INTENT(IN), OPTIONAL                                      :: RA, PI
    REAL_B, DIMENSION(SIZE(PT_COORD))                                 :: MAP_FACTOR_V
    
    REAL_B                                        :: RT, TPI  
    TYPE (RTETA), DIMENSION(SIZE(PT_COORD))       :: PT_RTETA

    IF (PRESENT(RA))THEN
       RT = RA
    ELSE
       RT = R_EARTH
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    SELECT CASE(P_PJ%TYPE_PJ)
      CASE('M') ; MAP_FACTOR_V(:) = _ONE_/(COS(PT_COORD(:)%LAT))
      CASE('S') ; MAP_FACTOR_V(:) = _TWO_/(_ONE_+P_PJ%POLE*SIN(PT_COORD(:)%LAT))
      CASE('L') ; PT_RTETA        = STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI)
                  MAP_FACTOR_V(:) = (P_PJ%KL*PT_RTETA(:)%R)/(RT*COS(PT_COORD(:)%LAT))
    END SELECT
  END FUNCTION MAP_FACTOR_V
! -------------------------------------------------------------------------------
  TYPE (PGN) FUNCTION GN_S(PT_COORD,P_PJ)
    ! PT_COORD in -+Radians??
    TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ  

    IF (P_PJ%TYPE_PJ == 'M') THEN
       GN_S%ONX = _ZERO_
       GN_S%ONY = _ONE_
    ELSE
       GN_S%ONX = -P_PJ%POLE*SIN(P_PJ%KL*(PT_COORD%LON-P_PJ%REF_PT%LON))
       GN_S%ONY = COS(P_PJ%KL*(PT_COORD%LON-P_PJ%REF_PT%LON))       
    END IF
  END FUNCTION GN_S
! -------------------------------------------------------------------------------
  FUNCTION GN_V(PT_COORD,P_PJ)
    ! PT_COORD in -+Radians??
    TYPE (LOLA), DIMENSION(:),  INTENT(IN)                            :: PT_COORD
    TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
    TYPE (PGN), DIMENSION(SIZE(PT_COORD))                             :: GN_V

    IF (P_PJ%TYPE_PJ == 'M') THEN
       GN_V(:)%ONX = _ZERO_
       GN_V(:)%ONY = _ONE_
    ELSE
       GN_V(:)%ONX = -P_PJ%POLE*SIN(P_PJ%KL*(PT_COORD(:)%LON-P_PJ%REF_PT%LON))
       GN_V(:)%ONY = COS(P_PJ%KL*(PT_COORD(:)%LON-P_PJ%REF_PT%LON))       
    END IF
  END FUNCTION GN_V
! -------------------------------------------------------------------------------
!
! =================== SUBROUTINE ================================================
!
! ******************* subroutine to make grid domain **************************** 
!
! -------------------------------------------------------------------------------
  SUBROUTINE MAKDO(REF_COORD,CENTER_COORD,PDEL,NB_PTS,GRID_COORD,GRID_MF,GRID_PGN,GRID_INFO,ERR_CODE,LIP,AUTO_STOP,PI,RA,KOUT)
    ! Input Coordinates are in -+Degrees, output in 0+Radians excepted in GRID_INFO : 0+D sauf Ref & Cen -+D
    TYPE (LOLA), INTENT(INOUT)                                        :: REF_COORD, CENTER_COORD
    TYPE (DELTA), INTENT(IN)                                          :: PDEL
    TYPE (NBPTS), INTENT(IN)                                          :: NB_PTS
    REAL_B, INTENT(IN), OPTIONAL                                      :: PI, RA
    LOGICAL, INTENT(IN), OPTIONAL                                     :: AUTO_STOP, LIP
    TYPE (LOLA), DIMENSION(NB_PTS%ONX,NB_PTS%ONY), INTENT(OUT)        :: GRID_COORD
    REAL_B, DIMENSION(NB_PTS%ONX,NB_PTS%ONY), INTENT(OUT)             :: GRID_MF
    TYPE (PGN), DIMENSION(NB_PTS%ONX,NB_PTS%ONY), INTENT(OUT)         :: GRID_PGN
    TYPE (DOMI), INTENT(OUT)                                          :: GRID_INFO
    TYPE (ERROR), INTENT(OUT)                                         :: ERR_CODE
    INTEGER_M, INTENT(IN), OPTIONAL                                   :: KOUT
 
    TYPE (ERROR), DIMENSION(-5:4)                 :: TAB_ERR_DEF = (/                                                     &
         ERROR (-_IFIVE_,  " : In Lambert, the pole must be out of the domain !"),                                          &
         ERROR (-_IFOUR_,  " : In Mercator, Deformations are too big out of [-85.0,85.0] !"),                               &
         ERROR (-_ITHREE_, " : Center point degrees coordinates out of bounds !"),                                          &
         ERROR (-_ITWO_,   " : Reference point degrees coordinates out of bounds !"),                                       &
         ERROR (-_IONE_,   " : Subroutine aborted, sorry ..."),                                                             &
         ERROR ( _IZERO_,  " : Subroutine finished successly."),                                                            &
         ERROR ( _IONE_,   " : Test OK, subroutine go ahead !"),                                                            &
         ERROR ( _ITWO_,   " : In Mercator, It's better to use Lambert or St.Pol.  if ABS(CENTER_LAT) > 20.0 !"),           &
         ERROR ( _ITHREE_, " : In St.Pol. , It's better to use Lambert or Mercator if ABS(CENTER_LAT) < 70.0 !"),           &
         ERROR ( _IFOUR_,  " : In Lambert , It's better to use St.Pol. or Mercator if ABS(REF_LAT) is out of [20.0,70.0] !")&
         /)
    REAL_B                                        :: RT, TPI, DTR
    INTEGER_M                                     :: i, j, TKOUT
    LOGICAL                                       :: TAS, TLIP
    TYPE (PARAM_PROJ)                             :: P_P
    TYPE (XY)                                     :: DUMMY_XY = XY (_ZERO_,_ZERO_)
    TYPE (LOLA)                                   :: DUMMY_COORD = LOLA (_ZERO_,_ZERO_)
    TYPE (PGN)                                    :: DUMMY_PGN = PGN (_ZERO_,_ZERO_)
    TYPE (XY), DIMENSION(NB_PTS%ONX,NB_PTS%ONY)   :: GRID_XY_C, GRID_XY_P 
    LOGICAL, DIMENSION(NB_PTS%ONX,NB_PTS%ONY)     :: M

    M = .TRUE.
    IF (PRESENT(LIP))THEN
       TLIP = LIP
    ELSE
       TLIP = _DEFP_
    END IF
    IF (PRESENT(KOUT))THEN
       TKOUT = KOUT
    ELSE
       TKOUT = _ISIX_
    END IF
    IF (PRESENT(AUTO_STOP))THEN
       TAS = AUTO_STOP
    ELSE
       TAS = .TRUE.
    END IF
    IF (PRESENT(RA))THEN
       RT = RA
    ELSE
       RT = R_EARTH
    END IF
    IF (PRESENT(PI)) THEN
       TPI = PI
    ELSE
       TPI = ASIN(_ONE_)*_TWO_
    END IF
    DTR = TPI/_PIDG_
    WRITE(TKOUT,*) "Begining of Makin Domain MAKDO subroutine"
    ! Validation of inputs LAT_LON coordinates or init ERR_CODE to no error
    ERR_CODE = TAB_ERR_DEF(VAL_COORD(REF_COORD,-_ITWO_,TPI))
    TEST_1: IF (RETURN_PRINT(ERR_CODE,_IONE_,TAS,TKOUT)) THEN; RETURN; END IF TEST_1 
    ERR_CODE = TAB_ERR_DEF(VAL_COORD(CENTER_COORD,-_ITHREE_,TPI))  
    TEST_2: IF (RETURN_PRINT(ERR_CODE,_ITWO_,TAS,TKOUT)) THEN; RETURN; END IF TEST_2  
    ! Compute parameters of projection and init of domain structures
    GRID_INFO%CT_COORD  = CENTER_COORD
    GRID_INFO%RF_COORD  = REF_COORD    
    P_P                 = REF_DATAS(REF_COORD,TPI,RT) 
    GRID_INFO%INFO_PROJ = P_P 
    ! Degrees to Radians
    CENTER_COORD%LON = CENTER_COORD%LON*DTR
    CENTER_COORD%LAT = CENTER_COORD%LAT*DTR
    REF_COORD        = P_P%REF_PT
    ! Compute XY grid points under CENTER origin
    DO i=_IONE_,NB_PTS%ONX
       DO j=_IONE_,NB_PTS%ONY
          GRID_XY_C(i,j)%X = (FLOAT(i)-(FLOAT(NB_PTS%ONX+_IONE_)/_TWO_))*PDEL%ONX
          GRID_XY_C(i,j)%Y = (FLOAT(j)-(FLOAT(NB_PTS%ONY+_IONE_)/_TWO_))*PDEL%ONY
       END DO
    END DO 
    ! Change XY coordinates in CENTER Origin in STD Origin
    GRID_XY_P = UNPACK(XY_NEW_TO_STD_ORIGIN(GRID_INFO%CT_COORD,PACK(GRID_XY_C,M),P_P,TPI),M,DUMMY_XY)
    ! Validation depending projection type
    SELECT CASE (P_P%TYPE_PJ) 
      CASE('M')
         ! Validation of Mercator projection
         IF (ABS(GRID_INFO%CT_COORD%LAT) > _20DG_)  ERR_CODE = TAB_ERR_DEF(_ITWO_)
         TEST_3: IF (RETURN_PRINT(ERR_CODE,_ITHREE_,TAS,TKOUT)) THEN; RETURN; END IF TEST_3
         IF (MAXVAL(ABS(GRID_XY_P(:,:)%Y)) > _THREE_*RT) ERR_CODE = TAB_ERR_DEF(-_IFOUR_)
         TEST_4: IF (RETURN_PRINT(ERR_CODE,_IFOUR_,TAS,TKOUT)) THEN; RETURN; END IF TEST_4
      CASE('S')
         ! Validation of Polar Stereographic projection
         IF (ABS(GRID_INFO%CT_COORD%LAT) < _70DG_) ERR_CODE = TAB_ERR_DEF(_ITHREE_)
         TEST_5: IF (RETURN_PRINT(ERR_CODE,_IFIVE_,TAS,TKOUT)) THEN; RETURN; END IF TEST_5
      CASE('L')
         ! Validation of Lambert projection
         IF ((ABS(GRID_INFO%RF_COORD%LAT) < _20DG_).OR.(ABS(GRID_INFO%RF_COORD%LAT) > _70DG_)) ERR_CODE = TAB_ERR_DEF(_IFOUR_)
         TEST_6: IF (RETURN_PRINT(ERR_CODE,_ISIX_,TAS,TKOUT)) THEN; RETURN; END IF TEST_6
         IF (((GRID_XY_P(1,1)%X*GRID_XY_P(NB_PTS%ONX,1)%X) < _ZERO_).AND.    &
             ((GRID_XY_P(1,1)%Y*GRID_XY_P(1,NB_PTS%ONY)%Y) < _ZERO_)) ERR_CODE = TAB_ERR_DEF(-_IFIVE_)
         TEST_7: IF (RETURN_PRINT(ERR_CODE,_ISEVEN_,TAS,TKOUT)) THEN; RETURN; END IF TEST_7
    END SELECT
    ! Compute ouputs datas depending projection type
    GRID_COORD             = UNPACK(XY_TO_LATLON(PACK(GRID_XY_P,M),P_P,TPI),M,DUMMY_COORD) 
    GRID_MF                = UNPACK(MAP_FACTOR(PACK(GRID_COORD,M),P_P,TPI,RT),M,_ZERO_)
    GRID_PGN               = UNPACK(GN(PACK(GRID_COORD,M),P_P),M,DUMMY_PGN)
    GRID_COORD             = UNPACK(ANGLE_DOMAIN(PACK(GRID_COORD,M),TPI,'0+','R'),M,DUMMY_COORD)
    ! Fill info structure  
    GRID_INFO%G_SIZE       = NB_PTS
    GRID_INFO%SW_COORD%LON = GRID_COORD(1,1)%LON/DTR
    GRID_INFO%SW_COORD%LAT = GRID_COORD(1,1)%LAT/DTR
    GRID_INFO%MF_SW        = GRID_MF(1,1)
    GRID_INFO%SE_COORD%LON = GRID_COORD(NB_PTS%ONX,1)%LON/DTR
    GRID_INFO%SE_COORD%LAT = GRID_COORD(NB_PTS%ONX,1)%LAT/DTR 
    GRID_INFO%MF_SE        = GRID_MF(NB_PTS%ONX,1)
    GRID_INFO%NE_COORD%LON = GRID_COORD(NB_PTS%ONX,NB_PTS%ONY)%LON/DTR
    GRID_INFO%NE_COORD%LAT = GRID_COORD(NB_PTS%ONX,NB_PTS%ONY)%LAT/DTR 
    GRID_INFO%MF_NE        = GRID_MF(NB_PTS%ONX,NB_PTS%ONY)
    GRID_INFO%NW_COORD%LON = GRID_COORD(1,NB_PTS%ONY)%LON/DTR
    GRID_INFO%NW_COORD%LAT = GRID_COORD(1,NB_PTS%ONY)%LAT/DTR
    GRID_INFO%MF_NW        = GRID_MF(1,NB_PTS%ONY)
    GRID_INFO%MF_RF        = MAP_FACTOR(REF_COORD,P_P,TPI,RT)
    GRID_INFO%MF_CT        = MAP_FACTOR(CENTER_COORD,P_P,TPI,RT)
    REF_COORD              = ANGLE_DOMAIN(REF_COORD,TPI,'0+','R')
    CENTER_COORD           = ANGLE_DOMAIN(CENTER_COORD,TPI,'0+','R')
    IF (TLIP) CALL INFO_PRINT(GRID_INFO,TKOUT,TPI)
    WRITE (TKOUT,*) "Subroutine last status when finished : "   
    IF (ERR_CODE%NUM == _IONE_) ERR_CODE = TAB_ERR_DEF(_IZERO_)
    TEST_8: IF (RETURN_PRINT(ERR_CODE,_IEIGHT_,TAS,TKOUT)) THEN; RETURN; END IF TEST_8   
  END SUBROUTINE MAKDO
! -------------------------------------------------------------------------------
END MODULE EGGPACK


