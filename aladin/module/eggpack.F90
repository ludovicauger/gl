MODULE EGGPACK

! Version 2002.1003 by JD GRIL

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! DOC !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! This package contains many usefull functions about Projection in "Tangent 
!Case" for Lambert Conic Comformal, Polar Stereographic and Mercator. A Domain
!Maker subroutine for grid points domain defined by its center is present.
! * The functions are classed in three types :
!  - Independants functions
!  - Specifics functions -| theses functions work for single point data structure
!  - Generics functions  -| or for array of single point data structure (rank of
!                         | array is one)
! * One subroutine to make domain

! -1- Decription of Functions :

!  -1.1- Independants functions : 

!    Theses functions have not direct relations with projection but are usefull 
!    for this package.

!->logical function RETURN_PRINT(CODE_ERR,NUM_TEST,AUTO_STOP) 

!     Return a logical to know if in case of error the the program will stop
!     or return an error code to the caller depending AUTO_STOP logical flag.
!     In every cases it prints informations (ERROR,WARNING,INFO,OK) contained in
!     CODE_ERR structure of type ERROR and NUM_TEST. It's used in subroutine
!     MAKDO. See how inside. 

!->function TYPE_PROJ(REF_COORD)

!     Return 1 character (M,L,S) depending the coordinates of reference point
!     REF_COORD structure of type LOLA (in Degrees).

!->real function POLE_IS (REF_COORD) 

!     Return pole location (South is -1.0, North is 1.0) for Polar Stereographic or
!     Lambert projections (return 0.0 in Mercator : no sense) depending the coor-
!     dinates of reference point REF_COORD structure of type LOLA (in Degrees).

!  -1.2- Specifics functions : 

!    These functions are only used in Polar Stereographic or Lambert projection
!    type. Depending the type of arguments (arrays or not) the generic caller-
!    name defined by interface selects the good one (suffixed by _V for arrays
!     or _S for scalars).
!    All of these functions are prefixed by STPL_; they use P_PJ structure of
!    type PARAM_PROJ (the most important of this package) that defines the 
!    parameters of the projection depending the reference point, see below.

!->type (RTETA) function STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,PI) result (PT_RTETA)

!->type (LOLA)  function STLP_RTETA_TO_LATLON(PT_RTETA,P_PJ,PI) result (PT_COORD)

!->type (XY)    function STLP_RTETA_TO_XY(PT_RTETA,P_PJ)        result (PT_XY)

!->type (RTETA) function STLP_XY_TO_RTETA(PT_XY,P_PJ,PI)        result (PT_RTETA)

!     These functions convert coordinates from LAT-LON (in Radians) to R-THETA
!     (in meters, radians) and from R-THETA to XY (in meters) and reverse. PT_???
!     are structures or arrays of structures. PT_XY coordinates are referenced by
!     STD (standard) origin that is projection of pole, the X axis is West to
!     East, the Y axis is South to North. PT_RTETA coordinates are referenced by
!     STD (standard) origin that is projection of pole, R is the distance to it,
!     TETA is angle with reference point longitude (negative in clockwise).
!            Remark -> PT_XY and PT_RTETA are on projection plane !

!  -1.3- Generics functions :

!    These functions are standards for all types of projections (M,L,S). the most
!    important is :

!->type (PARAM_PROJ) function REF_DATAS (REF_COORD,PI,RA) result (P_P) 

!      It defines a P_P structure of type PARAM_PROJ that creates all the
!    parameters needs by all specifics and generics functions : this structure
!    defines the type of projection depending the reference point coordinates
!    (in Degrees, inside you have the reference point coordinates in Radians).
!      For all others functions, the generic caller-name selects the good one
!    (suffixed by _V for arrays or _S for scalars) depending the type of 
!    arguments (arrays or not). they are three classes of functions :

!    a) changing origin of XY type of coordinates :

!     In Mercator projection the YX origin is the reference point, because 
!     projection of pole is non sense. 

!->type (XY) function XY_NEW_TO_STD_ORIGIN(NEW_ORIGIN_COORD,PT_XY_IN_NEW_ORIGIN,
!  P_PJ,PI) result (PT_XY_IN_STD_ORIGIN) 

!     This function changes coordinates PT_XY_IN_NEW_ORIGIN (may be an array)
!     relative to NEW_ORIGIN_COORD (in Degrees) to STD origin (depending of 
!     projection).

!->type (XY) function XY_STD_TO_NEW_ORIGIN(NEW_ORIGIN_COORD,PT_XY_IN_STD_ORIGIN,
!  P_PJ,PI) result (PT_XY_IN_NEW_ORIGIN)

!     This function changes coordinates PT_XY_IN_STD_ORIGIN (may be an array)
!     relative to STD origin (depending of projection) to NEW_ORIGIN_COORD 
!     (in Degrees).

!            Remark -> To pass PT_XY_IN_OLD_ORIGIN to PT_XY_IN_NEW_ORIGIN, you
!                      can do (or create your own function) :
!       PT_XY_IN_NEW_ORIGIN =                                                   &
!           XY_STD_TO_NEW_ORIGIN(NEW_ORIGIN_COORD,                              &
!           XY_NEW_TO_STD_ORIGIN(OLD_ORIGIN_COORD,PT_XY_IN_OLD_ORIGIN,P_PJ,PI), &
!                                                 P_PJ,PI)  

!    b) converting LAT-LON coordinates in XY and reverse :

!->type (XY)   function LATLON_TO_XY(PT_COORD,P_PJ,PI) result (PT_XY)

!->type (LOLA) function XY_TO_LATLON(PT_XY,P_PJ,PI)    result (PT_COORD)

!     These functions convert coordinates from LAT-LON (in Radians) to XY (in
!     meters) and reverse. PT_??? are structures or arrays of structures. PT_XY
!     coordinates are referenced by STD (standard) origin that is projection of
!     pole, for Lambert or Polar Stereographic projection or reference point for
!     Mercator; the X axis is West to East, the Y axis is South to North.
!            Remark -> PT_XY is on projection plane !

!    c) Map Factor,  projection of Geographical North : 

!->real function MAP_FACTOR(PT_COORD,P_PJ,PI,RA)

!     Compute Map Factor for PT_COORD (in Radians) (array of) structure of type
!     LOLA depending type of projection.

!->type (PGN) function GN(PT_COORD,P_PJ)  

!     Compute Projection of Geographical North unit vector on XY for PT_COORD (in
!     Radians) (array of) structure of type LOLA depending type of projection.

! -2- Decription of Subroutine :       

!  Subroutine MAKDO (make domain) use CENTER point of the Domain as the Origin 
!  of XY points.

!->subroutine MAKDO(REF_COORD,CENTER_COORD,PDEL,NB_PTS,GRID_COORD,GRID_MF,
!  GRID_PGN,GRID_INFO,ERR_CODE,AUTO_STOP,PI,RA)

!     This subroutine creates a grid domain usefull datas depending projection.
!     It makes validations tests, using functions of this package computes 
!     outputs.
!     The X and Y points are computed from the center in a 2 dimensional array
!     GRID_XY_C structure of type XY
!     To pass 2 dimensional arrays to one dimensional in functions we must 
!     use the pack F90 function and unpack for the reverse because all the
!     functions are defined in interfaces.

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

!            Remark -> the EBETA parameter in old EGGX is fully automatic
!                      for Lambert and Polar Stereographic : it depends only
!                      of reference longitude. In mercator, it has non sense
!                      because alls meridians are parallels to reference
!                      longitude.  

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Author : Jean-Daniel GRIL , CNRM/GMAP/EXT , March 28 2002
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! ******************* Definition of parameters **********************************

!     Include Kinds
!     -------------

#ifndef DEBUG
! force no print info in makdo by default
#define _DEFP_ .FALSE.
#else
! force print info in makdo by default
#define _DEFP_ .TRUE.
#endif
#ifndef CLASSIC
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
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
#define INTEGER(KIND=JPIM) INTEGER
#define REAL(KIND=JPRB) REAL
#define _IZERO_ 0
#define _IONE_ 1
#define _ITWO_ 2
#define _ITHREE_ 3
#define _IFOUR_ 4
#define _IFIVE_ 5
#define _ISIX_ 6
#define _ISEVEN_ 7
#define _IEIGHT_ 8

#define 0.5_JPRB 0.5
#define 0.0_JPRB 0.0
#define 1.0_JPRB 1.0
#define 2.0_JPRB 2.0
#define _THREE_ 3.0
#define _FOUR_ 4.0
#define _PIDG_ 180.0
#define _90DG_ 90.0
#define _70DG_ 70.0
#define _20DG_ 20.0
#define _REAR_ 6371229.
#endif

! ******************* Loading module ********************************************

USE EGGANGLES

IMPLICIT NONE

!     Physics constant
!     ----------------

REAL(KIND=JPRB), PARAMETER, PUBLIC                                           :: R_EARTH = _REAR_

! ******************* Definition of type ****************************************

TYPE ERROR  
INTEGER(KIND=JPIM)                :: NUM
CHARACTER(LEN=100)       :: TXT
END TYPE ERROR

TYPE PGN
REAL(KIND=JPRB)                   :: ONX, ONY
END TYPE PGN

TYPE NBPTS
INTEGER(KIND=JPIM)                :: ONX, ONY
END TYPE NBPTS

TYPE DELTA
REAL(KIND=JPRB)                   :: ONX, ONY
END TYPE DELTA

TYPE RTETA
REAL(KIND=JPRB)                   :: R, TETA
END TYPE RTETA

TYPE XY
REAL(KIND=JPRB)                   :: X, Y
END TYPE XY

TYPE PARAM_PROJ
TYPE (LOLA)              :: REF_PT
REAL(KIND=JPRB)                   :: KL, R_EQUATEUR, POLE
CHARACTER(LEN=1)         :: TYPE_PJ
END TYPE PARAM_PROJ

TYPE DOMI
TYPE (NBPTS)             :: G_SIZE
TYPE (LOLA)              :: CT_COORD, RF_COORD, SW_COORD, SE_COORD, NE_COORD, NW_COORD
REAL(KIND=JPRB)                   :: MF_CT, MF_RF, MF_SW, MF_SE, MF_NE, MF_NW
TYPE (PARAM_PROJ)        :: INFO_PROJ
END TYPE DOMI

! ******************* Definition of Interface ***********************************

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

! =================== FUNCTIONS =================================================

! ******************* Independants functions ************************************

! -------------------------------------------------------------------------------
SUBROUTINE INFO_DOMI_PRINT(YD_G_INFO,KOUT,PI)
TYPE (DOMI), INTENT(IN)                                           :: YD_G_INFO
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: KOUT 
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI  
INTEGER(KIND=JPIM)                                     :: TKOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:INFO_DOMI_PRINT',0,ZHOOK_HANDLE)
IF (PRESENT(KOUT))THEN
  TKOUT = KOUT
ELSE
  TKOUT = _ISIX_
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
CALL INFO_PRINT(YD_G_INFO%INFO_PROJ,TKOUT,TPI)
WRITE(TKOUT,*) "============================================================="
WRITE(TKOUT,*) "===   Informations about Domain Information Structure    ===="
WRITE(TKOUT,*) "============================================================="    
WRITE(TKOUT,*) 
WRITE(TKOUT,*) "  -Size of Domain (in points) :"
WRITE(TKOUT,'(13X,A7,10X,A7)') " On X  "," On Y  " 
WRITE(TKOUT,'(13X,I7,10X,I7)') YD_G_INFO%G_SIZE%ONX,YD_G_INFO%G_SIZE%ONY
WRITE(TKOUT,*) "  -Most important points informations :"
WRITE(TKOUT,'(1X,A7,1X,"|",1X,A9,1X,"|",1X,A8,1X,"|",1X,A16)') &
 & " Points ","Longitude","Latitude","   Map Factor   "   
WRITE(TKOUT,'(A47)') "------------------------------------------------"
WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
 & "Center ",YD_G_INFO%CT_COORD%LON,YD_G_INFO%CT_COORD%LAT,YD_G_INFO%MF_CT  
WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
 & "Refer. ",YD_G_INFO%RF_COORD%LON,YD_G_INFO%RF_COORD%LAT,YD_G_INFO%MF_RF  
WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
 & "S.West ",YD_G_INFO%SW_COORD%LON,YD_G_INFO%SW_COORD%LAT,YD_G_INFO%MF_SW  
WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
 & "S.East ",YD_G_INFO%SE_COORD%LON,YD_G_INFO%SE_COORD%LAT,YD_G_INFO%MF_SE  
WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
 & "N.East ",YD_G_INFO%NE_COORD%LON,YD_G_INFO%NE_COORD%LAT,YD_G_INFO%MF_NE  
WRITE(TKOUT,'(1X,A7,1X,"|",2X,F7.2,2X,"|",2X,F7.2,1X,"|",1X,G16.10)') &
 & "N.West ",YD_G_INFO%NW_COORD%LON,YD_G_INFO%NW_COORD%LAT,YD_G_INFO%MF_NW  
WRITE(TKOUT,*) "============================================================="   
IF (LHOOK) CALL DR_HOOK('EGGPACK:INFO_DOMI_PRINT',1,ZHOOK_HANDLE)
END SUBROUTINE INFO_DOMI_PRINT
! -------------------------------------------------------------------------------
SUBROUTINE INFO_PP_PRINT(P_P,KOUT,PI)
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_P
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: KOUT 
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI, DTR    
INTEGER(KIND=JPIM)                                     :: TKOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:INFO_PP_PRINT',0,ZHOOK_HANDLE)
IF (PRESENT(KOUT))THEN
  TKOUT = KOUT
ELSE
  TKOUT = _ISIX_
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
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
IF (LHOOK) CALL DR_HOOK('EGGPACK:INFO_PP_PRINT',1,ZHOOK_HANDLE)
END SUBROUTINE INFO_PP_PRINT
! -------------------------------------------------------------------------------
LOGICAL FUNCTION RETURN_PRINT(YD_CODE_ERR,K_NUM_TEST,AUTO_STOP,KOUT)
CHARACTER(LEN=36), PARAMETER                                      :: FMT = '(A25,I4," ; test number = ",I3,A100)'
TYPE (ERROR), INTENT(IN)                                          :: YD_CODE_ERR
INTEGER(KIND=JPIM), INTENT(IN)                                             :: K_NUM_TEST
LOGICAL, INTENT(IN), OPTIONAL                                     :: AUTO_STOP
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: KOUT 
    
CHARACTER(LEN=25)                             :: CL_ADD_TEXT
LOGICAL                                       :: TAS
INTEGER(KIND=JPIM)                                     :: TKOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:RETURN_PRINT',0,ZHOOK_HANDLE)
IF (PRESENT(KOUT))THEN
  TKOUT = KOUT
ELSE
  TKOUT = _ISIX_
ENDIF
IF (PRESENT(AUTO_STOP))THEN
  TAS = AUTO_STOP
ELSE
  TAS = .TRUE.
ENDIF
SELECT CASE (YD_CODE_ERR%NUM)
CASE(:-_IONE_) ; CL_ADD_TEXT = 'ERROR   : return value = '
CASE(_IZERO_)  ; CL_ADD_TEXT = 'OK      : return value = '
CASE(_IONE_)   ; CL_ADD_TEXT = 'INFO    : return value = '
CASE(_ITWO_:)  ; CL_ADD_TEXT = 'WARNING : return value = '
END SELECT
IF (YD_CODE_ERR%NUM < _IZERO_) WRITE (TKOUT,*) "Subroutine last status when aborted : " 
WRITE (TKOUT,FMT) CL_ADD_TEXT,YD_CODE_ERR%NUM,K_NUM_TEST,YD_CODE_ERR%TXT      
IF (YD_CODE_ERR%NUM < _IZERO_) THEN  
  IF (TAS) THEN
    STOP
  ELSE
    RETURN_PRINT = .TRUE.
  ENDIF
ELSE
  RETURN_PRINT = .FALSE.
ENDIF 
IF (LHOOK) CALL DR_HOOK('EGGPACK:RETURN_PRINT',1,ZHOOK_HANDLE)
END FUNCTION RETURN_PRINT
! -------------------------------------------------------------------------------
FUNCTION TYPE_PROJ(REF_COORD)
    ! REF_COORD in Degrees
TYPE (LOLA), INTENT(IN)                                           :: REF_COORD
CHARACTER(LEN=1)                                                  :: TYPE_PROJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:TYPE_PROJ',0,ZHOOK_HANDLE)
IF (REF_COORD%LAT == 0.0_JPRB) THEN
  TYPE_PROJ = "M"
ELSEIF (ABS(REF_COORD%LAT) == _90DG_) THEN
  TYPE_PROJ = "S"
ELSE
  TYPE_PROJ = "L"
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:TYPE_PROJ',1,ZHOOK_HANDLE)
END FUNCTION TYPE_PROJ 
! -------------------------------------------------------------------------------
REAL(KIND=JPRB) FUNCTION POLE_IS (REF_COORD)
    ! REF_COORD in Degrees
TYPE (LOLA), INTENT(IN)                                           :: REF_COORD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:POLE_IS',0,ZHOOK_HANDLE)
IF (REF_COORD%LAT == 0.0_JPRB) THEN
  POLE_IS = 0.0_JPRB
ELSE
  POLE_IS = SIGN(1.0_JPRB,REF_COORD%LAT)
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:POLE_IS',1,ZHOOK_HANDLE)
END FUNCTION POLE_IS
! -------------------------------------------------------------------------------

! ******************* Specifics functions ***************************************

! STPL : STEREOGRAPHIQUE POLAIRE / LAMBERT MODE FONCTIONS 
! Transform LAT-LON to R-TETA, R-TETA to XY in STD Origin and reverse (-+R)
! -------------------------------------------------------------------------------
TYPE (RTETA) FUNCTION STPL_LATLON_TO_RTETA_S(PT_COORD,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_COORD in Radians
TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STPL_LATLON_TO_RTETA_S',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
PT_RTETA%R    = P_PJ%R_EQUATEUR*((TAN((TPI/_FOUR_)-((P_PJ%POLE*PT_COORD%LAT)/2.0_JPRB)))**(P_PJ%KL))
PT_RTETA%TETA = P_PJ%KL*(PT_COORD%LON-P_PJ%REF_PT%LON)
IF (LHOOK) CALL DR_HOOK('EGGPACK:STPL_LATLON_TO_RTETA_S',1,ZHOOK_HANDLE)
END FUNCTION STPL_LATLON_TO_RTETA_S
! -------------------------------------------------------------------------------
TYPE (XY) FUNCTION STLP_RTETA_TO_XY_S(PT_RTETA,P_PJ) RESULT (PT_XY)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
TYPE (RTETA), INTENT(IN)                                          :: PT_RTETA
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_XY_S',0,ZHOOK_HANDLE)
PT_XY%X = PT_RTETA%R*SIN(PT_RTETA%TETA)
PT_XY%Y = -P_PJ%POLE*PT_RTETA%R*COS(PT_RTETA%TETA)
IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_XY_S',1,ZHOOK_HANDLE)
END FUNCTION STLP_RTETA_TO_XY_S
! -------------------------------------------------------------------------------
TYPE (RTETA) FUNCTION STLP_XY_TO_RTETA_S(PT_XY,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
TYPE (XY), INTENT(IN)                                             :: PT_XY
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI,TATNG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_XY_TO_RTETA_S',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
PT_RTETA%R    = SQRT((PT_XY%X*PT_XY%X)+(PT_XY%Y*PT_XY%Y))
IF (PT_XY%Y == 0.0_JPRB) THEN
  IF (PT_XY%X == 0.0_JPRB) THEN
    TATNG = TPI
  ELSE
    TATNG = SIGN(TPI/2.0_JPRB,-P_PJ%POLE*PT_XY%X)
  ENDIF
ELSE
  TATNG = ATAN(-P_PJ%POLE*(PT_XY%X/PT_XY%Y))
ENDIF
PT_RTETA%TETA = TPI*SIGN(1.0_JPRB,PT_XY%X)*(SIGN(0.5_JPRB,P_PJ%POLE*PT_XY%Y)+0.5_JPRB)+TATNG
IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_XY_TO_RTETA_S',1,ZHOOK_HANDLE)
    ! This term   : <-------------------------------------------------------------> modifies the value of atan() according 
    ! the square defined by :  y<0 => 0 ; x>0 and y>0 => pi ; x<0 and y>0 => -pi
END FUNCTION STLP_XY_TO_RTETA_S
! -------------------------------------------------------------------------------
TYPE (LOLA) FUNCTION STLP_RTETA_TO_LATLON_S(PT_RTETA,P_PJ,PI) RESULT (PT_COORD)
    ! PT_COORD in Radians
TYPE (RTETA), INTENT(IN)                                          :: PT_RTETA
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_LATLON_S',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
PT_COORD%LON = P_PJ%REF_PT%LON + PT_RTETA%TETA/P_PJ%KL
PT_COORD%LAT = P_PJ%POLE*((TPI/2.0_JPRB)-2.0_JPRB*ATAN((PT_RTETA%R/P_PJ%R_EQUATEUR)**(1.0_JPRB/P_PJ%KL)))
IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_LATLON_S',1,ZHOOK_HANDLE)
END FUNCTION STLP_RTETA_TO_LATLON_S
! -------------------------------------------------------------------------------
FUNCTION STPL_LATLON_TO_RTETA_V(PT_COORD,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_COORD in Radians
TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (RTETA), DIMENSION(SIZE(PT_COORD))                           :: PT_RTETA

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STPL_LATLON_TO_RTETA_V',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
PT_RTETA(:)%R    = P_PJ%R_EQUATEUR*((TAN((TPI/_FOUR_)-((P_PJ%POLE*PT_COORD(:)%LAT)/2.0_JPRB)))**(P_PJ%KL))
PT_RTETA(:)%TETA = P_PJ%KL*(PT_COORD(:)%LON-P_PJ%REF_PT%LON)
IF (LHOOK) CALL DR_HOOK('EGGPACK:STPL_LATLON_TO_RTETA_V',1,ZHOOK_HANDLE)
END FUNCTION STPL_LATLON_TO_RTETA_V
! -------------------------------------------------------------------------------
FUNCTION STLP_RTETA_TO_XY_V(PT_RTETA,P_PJ) RESULT (PT_XY)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
TYPE (RTETA), DIMENSION(:), INTENT(IN)                            :: PT_RTETA
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
TYPE (XY), DIMENSION(SIZE(PT_RTETA))                              :: PT_XY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_XY_V',0,ZHOOK_HANDLE)
PT_XY(:)%X = PT_RTETA(:)%R*SIN(PT_RTETA(:)%TETA)
PT_XY(:)%Y = -P_PJ%POLE*PT_RTETA(:)%R*COS(PT_RTETA(:)%TETA)
IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_XY_V',1,ZHOOK_HANDLE)
END FUNCTION STLP_RTETA_TO_XY_V
! -------------------------------------------------------------------------------
FUNCTION STLP_XY_TO_RTETA_V(PT_XY,P_PJ,PI) RESULT (PT_RTETA)
    ! PT_XY in STD Origin that is pole ( Y positive to North, X positive to East )
TYPE (XY), DIMENSION(:), INTENT(IN)                               :: PT_XY
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (RTETA), DIMENSION(SIZE(PT_XY))                              :: PT_RTETA
    
REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB), DIMENSION(SIZE(PT_XY))                :: Z_TATNG   
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_XY_TO_RTETA_V',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
PT_RTETA(:)%R    = SQRT((PT_XY(:)%X*PT_XY(:)%X)+(PT_XY(:)%Y*PT_XY(:)%Y))
WHERE (PT_XY(:)%Y == 0.0_JPRB)
  WHERE (PT_XY(:)%X == 0.0_JPRB)
    Z_TATNG = TPI
  ELSEWHERE
    Z_TATNG = SIGN(TPI/2.0_JPRB,-P_PJ%POLE*PT_XY(:)%X)
  ENDWHERE
ELSEWHERE
  Z_TATNG = ATAN(-P_PJ%POLE*(PT_XY(:)%X/PT_XY(:)%Y))
ENDWHERE
PT_RTETA(:)%TETA = TPI*SIGN(1.0_JPRB,PT_XY(:)%X)*(SIGN(0.5_JPRB,P_PJ%POLE*PT_XY(:)%Y)+0.5_JPRB)+Z_TATNG(:)
IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_XY_TO_RTETA_V',1,ZHOOK_HANDLE)
    ! This term      : <-------------------------------------------------------------------> modifies the value of atan() according 
    ! the square defined by :  y<0 => 0 ; x>0 and y>0 => pi ; x<0 and y>0 => -pi
END FUNCTION STLP_XY_TO_RTETA_V
! -------------------------------------------------------------------------------
FUNCTION STLP_RTETA_TO_LATLON_V(PT_RTETA,P_PJ,PI) RESULT (PT_COORD)
    ! PT_COORD in Radians
TYPE (RTETA), DIMENSION(:), INTENT(IN)                            :: PT_RTETA
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (LOLA), DIMENSION(SIZE(PT_RTETA))                            :: PT_COORD

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_LATLON_V',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
PT_COORD(:)%LON = P_PJ%REF_PT%LON + PT_RTETA(:)%TETA/P_PJ%KL
PT_COORD(:)%LAT = P_PJ%POLE*((TPI/2.0_JPRB)-2.0_JPRB*ATAN((PT_RTETA(:)%R/P_PJ%R_EQUATEUR)**(1.0_JPRB/P_PJ%KL)))
IF (LHOOK) CALL DR_HOOK('EGGPACK:STLP_RTETA_TO_LATLON_V',1,ZHOOK_HANDLE)
END FUNCTION STLP_RTETA_TO_LATLON_V
! -------------------------------------------------------------------------------

! ******************* Generics functions ****************************************

! Creation of Structure Definition projection type (-+D)
! -------------------------------------------------------------------------------
TYPE (PARAM_PROJ) FUNCTION REF_DATAS (REF_COORD,PI,RA) RESULT (P_P)
    ! REF_COORD in -+Degrees
TYPE (LOLA), INTENT(IN)                                           :: REF_COORD
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI, RA

REAL(KIND=JPRB)                                        :: RT, TPI, DTR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:REF_DATAS',0,ZHOOK_HANDLE)
IF (PRESENT(RA))THEN
  RT = RA
ELSE
  RT = R_EARTH
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
DTR = TPI/_PIDG_
    ! P_P%REF in -+Radians
P_P%REF_PT%LON  = REF_COORD%LON*DTR
P_P%REF_PT%LAT  = REF_COORD%LAT*DTR  
P_P%POLE        = POLE_IS(REF_COORD)
P_P%TYPE_PJ     = TYPE_PROJ(REF_COORD)
P_P%KL          = P_P%POLE*SIN(P_P%REF_PT%LAT)
IF (P_P%KL /= 0.0_JPRB) THEN
  P_P%R_EQUATEUR = RT*((COS(P_P%REF_PT%LAT))**(1.0_JPRB-P_P%KL))*(((1.0_JPRB+P_P%KL)**P_P%KL)/P_P%KL)
ELSE 
  P_P%R_EQUATEUR = RT
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:REF_DATAS',1,ZHOOK_HANDLE)
END FUNCTION REF_DATAS
! -------------------------------------------------------------------------------  
! Change of origine between STD and NEW and reverse (-+D) 
! -------------------------------------------------------------------------------
TYPE (XY) FUNCTION XY_NEW_TO_STD_ORIGIN_S(NEW_ORIGIN_COORD,PT_XY_IN_NEW_ORIGIN,P_PJ,PI) RESULT (PT_XY_IN_STD_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
TYPE (LOLA), INTENT(IN)                                           :: NEW_ORIGIN_COORD
TYPE (XY), INTENT(IN)                                             :: PT_XY_IN_NEW_ORIGIN
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI, DTR
TYPE (LOLA)                                   :: N_O_COORD
TYPE (XY)                                     :: N_O_PT_XY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_NEW_TO_STD_ORIGIN_S',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
DTR = TPI/_PIDG_
N_O_COORD%LON         = NEW_ORIGIN_COORD%LON*DTR
N_O_COORD%LAT         = NEW_ORIGIN_COORD%LAT*DTR
N_O_PT_XY             = LATLON_TO_XY(N_O_COORD,P_PJ,PI)  
PT_XY_IN_STD_ORIGIN%X = PT_XY_IN_NEW_ORIGIN%X+N_O_PT_XY%X
PT_XY_IN_STD_ORIGIN%Y = PT_XY_IN_NEW_ORIGIN%Y+N_O_PT_XY%Y    
IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_NEW_TO_STD_ORIGIN_S',1,ZHOOK_HANDLE)
END FUNCTION XY_NEW_TO_STD_ORIGIN_S
! -------------------------------------------------------------------------------
TYPE (XY) FUNCTION XY_STD_TO_NEW_ORIGIN_S(NEW_ORIGIN_COORD,PT_XY_IN_STD_ORIGIN,P_PJ,PI) RESULT (PT_XY_IN_NEW_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
TYPE (LOLA), INTENT(IN)                                           :: NEW_ORIGIN_COORD
TYPE (XY), INTENT(IN)                                             :: PT_XY_IN_STD_ORIGIN
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI, DTR
TYPE (LOLA)                                   :: N_O_COORD
TYPE (XY)                                     :: N_O_PT_XY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_STD_TO_NEW_ORIGIN_S',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
DTR = TPI/_PIDG_
N_O_COORD%LON         = NEW_ORIGIN_COORD%LON*DTR
N_O_COORD%LAT         = NEW_ORIGIN_COORD%LAT*DTR
N_O_PT_XY             = LATLON_TO_XY(N_O_COORD,P_PJ,PI)
PT_XY_IN_NEW_ORIGIN%X = PT_XY_IN_STD_ORIGIN%X-N_O_PT_XY%X
PT_XY_IN_NEW_ORIGIN%Y = PT_XY_IN_STD_ORIGIN%Y-N_O_PT_XY%Y
IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_STD_TO_NEW_ORIGIN_S',1,ZHOOK_HANDLE)
END FUNCTION XY_STD_TO_NEW_ORIGIN_S
! -------------------------------------------------------------------------------
FUNCTION XY_NEW_TO_STD_ORIGIN_V(NEW_ORIGIN_COORD,PT_XY_IN_NEW_ORIGIN,P_PJ,PI) RESULT (PT_XY_IN_STD_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
TYPE (LOLA), INTENT(IN)                                           :: NEW_ORIGIN_COORD
TYPE (XY), DIMENSION(:), INTENT(IN)                               :: PT_XY_IN_NEW_ORIGIN
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ  
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (XY), DIMENSION(SIZE(PT_XY_IN_NEW_ORIGIN))                   :: PT_XY_IN_STD_ORIGIN 

REAL(KIND=JPRB)                                        :: TPI, DTR
TYPE (LOLA)                                   :: N_O_COORD
TYPE (XY)                                     :: N_O_PT_XY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_NEW_TO_STD_ORIGIN_V',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
DTR = TPI/_PIDG_

N_O_COORD%LON            = NEW_ORIGIN_COORD%LON*DTR
N_O_COORD%LAT            = NEW_ORIGIN_COORD%LAT*DTR
N_O_PT_XY                = LATLON_TO_XY(N_O_COORD,P_PJ,PI) 
PT_XY_IN_STD_ORIGIN(:)%X = PT_XY_IN_NEW_ORIGIN(:)%X+N_O_PT_XY%X
PT_XY_IN_STD_ORIGIN(:)%Y = PT_XY_IN_NEW_ORIGIN(:)%Y+N_O_PT_XY%Y    
IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_NEW_TO_STD_ORIGIN_V',1,ZHOOK_HANDLE)
END FUNCTION XY_NEW_TO_STD_ORIGIN_V
! -------------------------------------------------------------------------------
FUNCTION XY_STD_TO_NEW_ORIGIN_V(YL_NEW_ORIGIN_COORD,YL_PT_XY_IN_STD_ORIGIN,P_PJ,PI) RESULT (YD_PT_XY_IN_NEW_ORIGIN)
    ! NEW_ORIGIN_COORD in -+Degrees
TYPE (LOLA), INTENT(IN)                                           :: YL_NEW_ORIGIN_COORD
TYPE (XY), DIMENSION(:), INTENT(IN)                               :: YL_PT_XY_IN_STD_ORIGIN
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (XY), DIMENSION(SIZE(YL_PT_XY_IN_STD_ORIGIN))                   :: YD_PT_XY_IN_NEW_ORIGIN

REAL(KIND=JPRB)                                        :: TPI, DTR
TYPE (LOLA)                                   :: YL_N_O_COORD
TYPE (XY)                                     :: YL_N_O_PT_XY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_STD_TO_NEW_ORIGIN_V',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
DTR = TPI/_PIDG_
YL_N_O_COORD%LON            = YL_NEW_ORIGIN_COORD%LON*DTR
YL_N_O_COORD%LAT            = YL_NEW_ORIGIN_COORD%LAT*DTR
YL_N_O_PT_XY                = LATLON_TO_XY(YL_N_O_COORD,P_PJ,PI)
YD_PT_XY_IN_NEW_ORIGIN(:)%X = YL_PT_XY_IN_STD_ORIGIN(:)%X-YL_N_O_PT_XY%X
YD_PT_XY_IN_NEW_ORIGIN(:)%Y = YL_PT_XY_IN_STD_ORIGIN(:)%Y-YL_N_O_PT_XY%Y
IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_STD_TO_NEW_ORIGIN_V',1,ZHOOK_HANDLE)
END FUNCTION XY_STD_TO_NEW_ORIGIN_V
! -------------------------------------------------------------------------------  
! Coordinates transforms between XY in STD Origin and LAT-LON (-+R)
! -------------------------------------------------------------------------------
TYPE (XY) FUNCTION LATLON_TO_XY_S(PT_COORD,P_PJ,PI) RESULT (PT_XY)
    ! PT_COORD in -+Radians
    ! PT_XY in STD Origin 
TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:LATLON_TO_XY_S',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (P_PJ%TYPE_PJ /= "M") THEN
  PT_XY   = STLP_RTETA_TO_XY(STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI),P_PJ)
ELSE
  PT_XY%X = (PT_COORD%LON-P_PJ%REF_PT%LON)*P_PJ%R_EQUATEUR
  PT_XY%Y = -P_PJ%R_EQUATEUR*LOG(TAN((TPI/_FOUR_)-(PT_COORD%LAT/2.0_JPRB)))
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:LATLON_TO_XY_S',1,ZHOOK_HANDLE)
END FUNCTION LATLON_TO_XY_S
! -------------------------------------------------------------------------------
TYPE (LOLA) FUNCTION XY_TO_LATLON_S(PT_XY,P_PJ,PI) RESULT (PT_COORD)
    ! PT_XY in STD Origin 
    ! PT_COORD in -+Radians??
TYPE (XY), INTENT(IN)                                             :: PT_XY
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_TO_LATLON_S',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (P_PJ%TYPE_PJ /= "M") THEN
  PT_COORD     = STLP_RTETA_TO_LATLON(STLP_XY_TO_RTETA(PT_XY,P_PJ,TPI),P_PJ,TPI)
ELSE
  PT_COORD%LON = P_PJ%REF_PT%LON+(PT_XY%X/P_PJ%R_EQUATEUR)
  PT_COORD%LAT = (TPI/2.0_JPRB)-2.0_JPRB*ATAN(EXP(-(PT_XY%Y/P_PJ%R_EQUATEUR))) 
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_TO_LATLON_S',1,ZHOOK_HANDLE)
END FUNCTION XY_TO_LATLON_S
! -------------------------------------------------------------------------------
FUNCTION LATLON_TO_XY_V(PT_COORD,P_PJ,PI) RESULT (PT_XY)
    ! PT_COORD in -+Radians
    ! PT_XY in STD Origin 
TYPE (LOLA), DIMENSION(:), INTENT(IN)                             :: PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (XY), DIMENSION(SIZE(PT_COORD))                              :: PT_XY

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:LATLON_TO_XY_V',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (P_PJ%TYPE_PJ /= "M") THEN
  PT_XY      = STLP_RTETA_TO_XY(STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI),P_PJ)
ELSE
  PT_XY(:)%X = (PT_COORD(:)%LON-P_PJ%REF_PT%LON)*P_PJ%R_EQUATEUR
  PT_XY(:)%Y = -P_PJ%R_EQUATEUR*LOG(TAN((TPI/_FOUR_)-(PT_COORD(:)%LAT/2.0_JPRB)))
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:LATLON_TO_XY_V',1,ZHOOK_HANDLE)
END FUNCTION LATLON_TO_XY_V
! -------------------------------------------------------------------------------
FUNCTION XY_TO_LATLON_V(YL_PT_XY,P_PJ,PI) RESULT (PT_COORD)
    ! PT_XY in STD Origin 
    ! PT_COORD in -+Radians??
TYPE (XY), DIMENSION(:), INTENT(IN)                               :: YL_PT_XY
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI
TYPE (LOLA), DIMENSION(SIZE(YL_PT_XY))                               :: PT_COORD

REAL(KIND=JPRB)                                        :: TPI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_TO_LATLON_V',0,ZHOOK_HANDLE)
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
IF (P_PJ%TYPE_PJ /= "M") THEN
  PT_COORD        = STLP_RTETA_TO_LATLON(STLP_XY_TO_RTETA(YL_PT_XY,P_PJ,TPI),P_PJ,TPI)
ELSE
  PT_COORD(:)%LON = P_PJ%REF_PT%LON+(YL_PT_XY(:)%X/P_PJ%R_EQUATEUR)
  PT_COORD(:)%LAT = (TPI/2.0_JPRB)-2.0_JPRB*ATAN(EXP(-(YL_PT_XY(:)%Y/P_PJ%R_EQUATEUR))) 
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:XY_TO_LATLON_V',1,ZHOOK_HANDLE)
END FUNCTION XY_TO_LATLON_V
! -------------------------------------------------------------------------------  
! Functions MAP_FACTOR and GN 
! -------------------------------------------------------------------------------
REAL(KIND=JPRB) FUNCTION MAP_FACTOR_S(PT_COORD,P_PJ,PI,RA)
    ! PT_COORD in -+Radians??
TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: RA, PI

REAL(KIND=JPRB)                                        :: RT, TPI 
TYPE (RTETA)                                  :: PT_RTETA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:MAP_FACTOR_S',0,ZHOOK_HANDLE)
IF (PRESENT(RA))THEN
  RT = RA
ELSE
  RT = R_EARTH
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
SELECT CASE(P_PJ%TYPE_PJ)
CASE('M') ; MAP_FACTOR_S = 1.0_JPRB/(COS(PT_COORD%LAT))
CASE('S') ; MAP_FACTOR_S = 2.0_JPRB/(1.0_JPRB+P_PJ%POLE*SIN(PT_COORD%LAT))
CASE('L') ; PT_RTETA     = STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI)
  MAP_FACTOR_S = (P_PJ%KL*PT_RTETA%R)/(RT*COS(PT_COORD%LAT))
END SELECT
IF (LHOOK) CALL DR_HOOK('EGGPACK:MAP_FACTOR_S',1,ZHOOK_HANDLE)
END FUNCTION MAP_FACTOR_S
! -------------------------------------------------------------------------------
FUNCTION MAP_FACTOR_V(PT_COORD,P_PJ,PI,RA)
    ! PT_COORD in -+Radians??
TYPE (LOLA), DIMENSION(:),  INTENT(IN)                            :: PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: RA, PI
REAL(KIND=JPRB), DIMENSION(SIZE(PT_COORD))                                 :: MAP_FACTOR_V
    
REAL(KIND=JPRB)                                        :: RT, TPI  
TYPE (RTETA), DIMENSION(SIZE(PT_COORD))       :: YL_PT_RTETA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:MAP_FACTOR_V',0,ZHOOK_HANDLE)
IF (PRESENT(RA))THEN
  RT = RA
ELSE
  RT = R_EARTH
ENDIF
IF (PRESENT(PI)) THEN
  TPI = PI
ELSE
  TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
SELECT CASE(P_PJ%TYPE_PJ)
CASE('M') ; MAP_FACTOR_V(:) = 1.0_JPRB/(COS(PT_COORD(:)%LAT))
CASE('S') ; MAP_FACTOR_V(:) = 2.0_JPRB/(1.0_JPRB+P_PJ%POLE*SIN(PT_COORD(:)%LAT))
CASE('L') ; YL_PT_RTETA        = STPL_LATLON_TO_RTETA(PT_COORD,P_PJ,TPI)
  MAP_FACTOR_V(:) = (P_PJ%KL*YL_PT_RTETA(:)%R)/(RT*COS(PT_COORD(:)%LAT))
END SELECT
IF (LHOOK) CALL DR_HOOK('EGGPACK:MAP_FACTOR_V',1,ZHOOK_HANDLE)
END FUNCTION MAP_FACTOR_V
! -------------------------------------------------------------------------------
TYPE (PGN) FUNCTION GN_S(PT_COORD,P_PJ)
    ! PT_COORD in -+Radians??
TYPE (LOLA), INTENT(IN)                                           :: PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: P_PJ  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:GN_S',0,ZHOOK_HANDLE)
IF (P_PJ%TYPE_PJ == 'M') THEN
  GN_S%ONX = 0.0_JPRB
  GN_S%ONY = 1.0_JPRB
ELSE
  GN_S%ONX = -P_PJ%POLE*SIN(P_PJ%KL*(PT_COORD%LON-P_PJ%REF_PT%LON))
  GN_S%ONY = COS(P_PJ%KL*(PT_COORD%LON-P_PJ%REF_PT%LON))       
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:GN_S',1,ZHOOK_HANDLE)
END FUNCTION GN_S
! -------------------------------------------------------------------------------
FUNCTION GN_V(YD_PT_COORD,YD_P_PJ)
    ! PT_COORD in -+Radians??
TYPE (LOLA), DIMENSION(:),  INTENT(IN)                            :: YD_PT_COORD
TYPE (PARAM_PROJ), INTENT(IN)                                     :: YD_P_PJ
TYPE (PGN), DIMENSION(SIZE(YD_PT_COORD))                             :: GN_V
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:GN_V',0,ZHOOK_HANDLE)
IF (YD_P_PJ%TYPE_PJ == 'M') THEN
  GN_V(:)%ONX = 0.0_JPRB
  GN_V(:)%ONY = 1.0_JPRB
ELSE
  GN_V(:)%ONX = -YD_P_PJ%POLE*SIN(YD_P_PJ%KL*(YD_PT_COORD(:)%LON-YD_P_PJ%REF_PT%LON))
  GN_V(:)%ONY = COS(YD_P_PJ%KL*(YD_PT_COORD(:)%LON-YD_P_PJ%REF_PT%LON))       
ENDIF
IF (LHOOK) CALL DR_HOOK('EGGPACK:GN_V',1,ZHOOK_HANDLE)
END FUNCTION GN_V
! -------------------------------------------------------------------------------

! =================== SUBROUTINE ================================================

! ******************* subroutine to make grid domain **************************** 

! -------------------------------------------------------------------------------
SUBROUTINE MAKDO(YD_REF_COORD,YD_CENTER_COORD,YD_PDEL,YD_NB_PTS,YD_GRID_COORD,P_GRID_MF,YD_GRID_PGN,YD_GRID_INFO,YD_ERR_CODE,LD_LIP,LD_AUTO_STOP,PI,P_RA,KOUT)
    ! Input Coordinates are in -+Degrees, output in 0+Radians excepted in GRID_INFO : 0+D sauf Ref & Cen -+D
TYPE (LOLA), INTENT(INOUT)                                        :: YD_REF_COORD, YD_CENTER_COORD
TYPE (DELTA), INTENT(IN)                                          :: YD_PDEL
TYPE (NBPTS), INTENT(IN)                                          :: YD_NB_PTS
REAL(KIND=JPRB), INTENT(IN), OPTIONAL                                      :: PI, P_RA
LOGICAL, INTENT(IN), OPTIONAL                                     :: LD_AUTO_STOP, LD_LIP
TYPE (LOLA), DIMENSION(YD_NB_PTS%ONX,YD_NB_PTS%ONY), INTENT(OUT)        :: YD_GRID_COORD
REAL(KIND=JPRB), DIMENSION(YD_NB_PTS%ONX,YD_NB_PTS%ONY), INTENT(OUT)             :: P_GRID_MF
TYPE (PGN), DIMENSION(YD_NB_PTS%ONX,YD_NB_PTS%ONY), INTENT(OUT)         :: YD_GRID_PGN
TYPE (DOMI), INTENT(OUT)                                          :: YD_GRID_INFO
TYPE (ERROR), INTENT(OUT)                                         :: YD_ERR_CODE
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                                   :: KOUT
 
TYPE (ERROR), DIMENSION(-5:4)                 :: YL_TAB_ERR_DEF = (/                                                     &
 & ERROR (-_IFIVE_,  " : In Lambert, the pole must be out of the domain !"),                                          &
 & ERROR (-_IFOUR_,  " : In Mercator, Deformations are too big out of [-85.0,85.0] !"),                               &
 & ERROR (-_ITHREE_, " : Center point degrees coordinates out of bounds !"),                                          &
 & ERROR (-_ITWO_,   " : Reference point degrees coordinates out of bounds !"),                                       &
 & ERROR (-_IONE_,   " : Subroutine aborted, sorry ..."),                                                             &
 & ERROR ( _IZERO_,  " : Subroutine finished successly."),                                                            &
 & ERROR ( _IONE_,   " : Test OK, subroutine go ahead !"),                                                            &
 & ERROR ( _ITWO_,   " : In Mercator, It's better to use Lambert or St.Pol.  if ABS(CENTER_LAT) > 20.0 !"),           &
 & ERROR ( _ITHREE_, " : In St.Pol. , It's better to use Lambert or Mercator if ABS(CENTER_LAT) < 70.0 !"),           &
 & ERROR ( _IFOUR_,  " : In Lambert , It's better to use St.Pol. or Mercator if ABS(REF_LAT) is out of [20.0,70.0] !")&
 & /)  
REAL(KIND=JPRB)                                        :: Z_RT, Z_TPI, Z_DTR
INTEGER(KIND=JPIM)                                     :: i, j, I_TKOUT
LOGICAL                                       :: LL_TAS, LL_TLIP
TYPE (PARAM_PROJ)                             :: YL_P_P
TYPE (XY)                                     :: YL_DUMMY_XY = XY (0.0_JPRB,0.0_JPRB)
TYPE (LOLA)                                   :: YL_DUMMY_COORD = LOLA (0.0_JPRB,0.0_JPRB)
TYPE (PGN)                                    :: YL_DUMMY_PGN = PGN (0.0_JPRB,0.0_JPRB)
TYPE (XY), DIMENSION(YD_NB_PTS%ONX,YD_NB_PTS%ONY)   :: YL_GRID_XY_C, YL_GRID_XY_P 
LOGICAL, DIMENSION(YD_NB_PTS%ONX,YD_NB_PTS%ONY)     :: LL_M
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',0,ZHOOK_HANDLE)
LL_M = .TRUE.
IF (PRESENT(LD_LIP))THEN
  LL_TLIP = LD_LIP
ELSE
  LL_TLIP = _DEFP_
ENDIF
IF (PRESENT(KOUT))THEN
  I_TKOUT = KOUT
ELSE
  I_TKOUT = _ISIX_
ENDIF
IF (PRESENT(LD_AUTO_STOP))THEN
  LL_TAS = LD_AUTO_STOP
ELSE
  LL_TAS = .TRUE.
ENDIF
IF (PRESENT(P_RA))THEN
  Z_RT = P_RA
ELSE
  Z_RT = R_EARTH
ENDIF
IF (PRESENT(PI)) THEN
  Z_TPI = PI
ELSE
  Z_TPI = ASIN(1.0_JPRB)*2.0_JPRB
ENDIF
Z_DTR = Z_TPI/_PIDG_
WRITE(I_TKOUT,*) "Begining of Makin Domain MAKDO subroutine"
    ! Validation of inputs LAT_LON coordinates or init ERR_CODE to no error
YD_ERR_CODE = YL_TAB_ERR_DEF(VAL_COORD(YD_REF_COORD,-_ITWO_,Z_TPI))
TEST_1: IF (RETURN_PRINT(YD_ERR_CODE,_IONE_,LL_TAS,I_TKOUT)) THEN  
  IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
  RETURN  
ENDIF TEST_1 
YD_ERR_CODE = YL_TAB_ERR_DEF(VAL_COORD(YD_CENTER_COORD,-_ITHREE_,Z_TPI))  
TEST_2: IF (RETURN_PRINT(YD_ERR_CODE,_ITWO_,LL_TAS,I_TKOUT)) THEN  
  IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
  RETURN  
ENDIF TEST_2  
    ! Compute parameters of projection and init of domain structures
YD_GRID_INFO%CT_COORD  = YD_CENTER_COORD
YD_GRID_INFO%RF_COORD  = YD_REF_COORD    
YL_P_P                 = REF_DATAS(YD_REF_COORD,Z_TPI,Z_RT) 
YD_GRID_INFO%INFO_PROJ = YL_P_P 
    ! Degrees to Radians
YD_CENTER_COORD%LON = YD_CENTER_COORD%LON*Z_DTR
YD_CENTER_COORD%LAT = YD_CENTER_COORD%LAT*Z_DTR
YD_REF_COORD        = YL_P_P%REF_PT
    ! Compute XY grid points under CENTER origin
DO i=_IONE_,YD_NB_PTS%ONX
  DO j=_IONE_,YD_NB_PTS%ONY
    YL_GRID_XY_C(i,j)%X = (REAL(i)-(REAL(YD_NB_PTS%ONX+_IONE_)/2.0_JPRB))*YD_PDEL%ONX
    YL_GRID_XY_C(i,j)%Y = (REAL(j)-(REAL(YD_NB_PTS%ONY+_IONE_)/2.0_JPRB))*YD_PDEL%ONY
  ENDDO
ENDDO 
    ! Change XY coordinates in CENTER Origin in STD Origin
YL_GRID_XY_P = UNPACK(XY_NEW_TO_STD_ORIGIN(YD_GRID_INFO%CT_COORD,PACK(YL_GRID_XY_C,LL_M),YL_P_P,Z_TPI),LL_M,YL_DUMMY_XY)
    ! Validation depending projection type
SELECT CASE (YL_P_P%TYPE_PJ) 
CASE('LL_M')
         ! Validation of Mercator projection
  IF (ABS(YD_GRID_INFO%CT_COORD%LAT) > _20DG_)  YD_ERR_CODE = YL_TAB_ERR_DEF(_ITWO_)
  TEST_3: IF (RETURN_PRINT(YD_ERR_CODE,_ITHREE_,LL_TAS,I_TKOUT)) THEN  
    IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
    RETURN  
  ENDIF TEST_3
  IF (MAXVAL(ABS(YL_GRID_XY_P(:,:)%Y)) > _THREE_*Z_RT) YD_ERR_CODE = YL_TAB_ERR_DEF(-_IFOUR_)
  TEST_4: IF (RETURN_PRINT(YD_ERR_CODE,_IFOUR_,LL_TAS,I_TKOUT)) THEN  
    IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
    RETURN  
  ENDIF TEST_4
CASE('S')
         ! Validation of Polar Stereographic projection
  IF (ABS(YD_GRID_INFO%CT_COORD%LAT) < _70DG_) YD_ERR_CODE = YL_TAB_ERR_DEF(_ITHREE_)
  TEST_5: IF (RETURN_PRINT(YD_ERR_CODE,_IFIVE_,LL_TAS,I_TKOUT)) THEN  
    IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
    RETURN  
  ENDIF TEST_5
CASE('L')
         ! Validation of Lambert projection
  IF ((ABS(YD_GRID_INFO%RF_COORD%LAT) < _20DG_).OR.(ABS(YD_GRID_INFO%RF_COORD%LAT) > _70DG_)) YD_ERR_CODE = YL_TAB_ERR_DEF(_IFOUR_)
  TEST_6: IF (RETURN_PRINT(YD_ERR_CODE,_ISIX_,LL_TAS,I_TKOUT)) THEN  
    IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
    RETURN  
  ENDIF TEST_6
  IF (((YL_GRID_XY_P(1,1)%X*YL_GRID_XY_P(YD_NB_PTS%ONX,1)%X) < 0.0_JPRB).AND.    &
   & ((YL_GRID_XY_P(1,1)%Y*YL_GRID_XY_P(1,YD_NB_PTS%ONY)%Y) < 0.0_JPRB)) YD_ERR_CODE = YL_TAB_ERR_DEF(-_IFIVE_)  
  TEST_7: IF (RETURN_PRINT(YD_ERR_CODE,_ISEVEN_,LL_TAS,I_TKOUT)) THEN  
    IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
    RETURN  
  ENDIF TEST_7
END SELECT
    ! Compute ouputs datas depending projection type
YD_GRID_COORD             = UNPACK(XY_TO_LATLON(PACK(YL_GRID_XY_P,LL_M),YL_P_P,Z_TPI),LL_M,YL_DUMMY_COORD) 
P_GRID_MF                = UNPACK(MAP_FACTOR(PACK(YD_GRID_COORD,LL_M),YL_P_P,Z_TPI,Z_RT),LL_M,0.0_JPRB)
YD_GRID_PGN               = UNPACK(GN(PACK(YD_GRID_COORD,LL_M),YL_P_P),LL_M,YL_DUMMY_PGN)
YD_GRID_COORD             = UNPACK(ANGLE_DOMAIN(PACK(YD_GRID_COORD,LL_M),Z_TPI,'0+','R'),LL_M,YL_DUMMY_COORD)
    ! Fill info structure  
YD_GRID_INFO%G_SIZE       = YD_NB_PTS
YD_GRID_INFO%SW_COORD%LON = YD_GRID_COORD(1,1)%LON/Z_DTR
YD_GRID_INFO%SW_COORD%LAT = YD_GRID_COORD(1,1)%LAT/Z_DTR
YD_GRID_INFO%MF_SW        = P_GRID_MF(1,1)
YD_GRID_INFO%SE_COORD%LON = YD_GRID_COORD(YD_NB_PTS%ONX,1)%LON/Z_DTR
YD_GRID_INFO%SE_COORD%LAT = YD_GRID_COORD(YD_NB_PTS%ONX,1)%LAT/Z_DTR 
YD_GRID_INFO%MF_SE        = P_GRID_MF(YD_NB_PTS%ONX,1)
YD_GRID_INFO%NE_COORD%LON = YD_GRID_COORD(YD_NB_PTS%ONX,YD_NB_PTS%ONY)%LON/Z_DTR
YD_GRID_INFO%NE_COORD%LAT = YD_GRID_COORD(YD_NB_PTS%ONX,YD_NB_PTS%ONY)%LAT/Z_DTR 
YD_GRID_INFO%MF_NE        = P_GRID_MF(YD_NB_PTS%ONX,YD_NB_PTS%ONY)
YD_GRID_INFO%NW_COORD%LON = YD_GRID_COORD(1,YD_NB_PTS%ONY)%LON/Z_DTR
YD_GRID_INFO%NW_COORD%LAT = YD_GRID_COORD(1,YD_NB_PTS%ONY)%LAT/Z_DTR
YD_GRID_INFO%MF_NW        = P_GRID_MF(1,YD_NB_PTS%ONY)
YD_GRID_INFO%MF_RF        = MAP_FACTOR(YD_REF_COORD,YL_P_P,Z_TPI,Z_RT)
YD_GRID_INFO%MF_CT        = MAP_FACTOR(YD_CENTER_COORD,YL_P_P,Z_TPI,Z_RT)
YD_REF_COORD              = ANGLE_DOMAIN(YD_REF_COORD,Z_TPI,'0+','R')
YD_CENTER_COORD           = ANGLE_DOMAIN(YD_CENTER_COORD,Z_TPI,'0+','R')
IF (LL_TLIP) CALL INFO_PRINT(YD_GRID_INFO,I_TKOUT,Z_TPI)
WRITE (I_TKOUT,*) "Subroutine last status when finished : "   
IF (YD_ERR_CODE%NUM == _IONE_) YD_ERR_CODE = YL_TAB_ERR_DEF(_IZERO_)
TEST_8: IF (RETURN_PRINT(YD_ERR_CODE,_IEIGHT_,LL_TAS,I_TKOUT)) THEN  
  IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
  RETURN  
ENDIF TEST_8   
IF (LHOOK) CALL DR_HOOK('EGGPACK:MAKDO',1,ZHOOK_HANDLE)
END SUBROUTINE MAKDO
! -------------------------------------------------------------------------------
END MODULE EGGPACK

