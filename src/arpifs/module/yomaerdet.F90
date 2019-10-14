MODULE YOMAERDET

USE PARKIND1, ONLY  : JPIM, JPRB
USE RTTOV_CONST , ONLY  : INST_ID_AIRS, INST_ID_CRIS 

IMPLICIT NONE

SAVE

! Sets up structures to be used in processing of AIRS and IASI.

! 1st Feb 2006   Original Version    J. Letertre-Danczak

INTEGER(KIND=JPIM), Parameter :: JP__Min_Sensor_Index = INST_ID_AIRS
INTEGER(KIND=JPIM), Parameter :: JP__Max_Sensor_Index = INST_ID_CRIS

TYPE Aerosol_Detect_Type
   INTEGER(KIND=JPIM)          :: M__Sensor        ! Unique ID for sensor

   INTEGER(KIND=JPIM) :: N__Num_Aerosol_Tests

   INTEGER(KIND=JPIM), POINTER :: N__Num_Aerosol_Chans(:)

   INTEGER(KIND=JPIM), POINTER :: N__Aerosol_Chans(:,:)
   INTEGER(KIND=JPIM)          :: N__Mean_Aerosol_Chans
   REAL(KIND=JPRB),POINTER     :: R__Aerosol_TBD(:,:)

END TYPE Aerosol_Detect_Type
    
TYPE(Aerosol_Detect_Type) :: &
&             S__Aerosol_Detect_Setup(JP__Min_Sensor_Index:JP__Max_Sensor_Index)


END MODULE YOMAERDET
