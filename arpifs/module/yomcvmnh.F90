MODULE YOMCVMNH

!Module to define the parameters of the KFB
!convection parametrization of MNH.

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!--------------------------------------------

!LDEEP : Control Key to deep convection scheme
!LSHALLOW : Control key to shallow convection scheme
!LDIAGCONV : Control key to compute diagnostics on convection
!LSETTADJ : logical to set convective adjustment time by user
!LREFRESH_ALL ! refresh or not tendencies at every call
!LDOWN ! take or not convective downdrafts into account 

!OTADJD : user specified time step to call deep convection
!OTADJS : user specified time step to call shallow convection

!NSETENS : use of several calls to deep_conv (0 only one call)
!NIICE : USe of Ice in convection 1 yes 0 no

LOGICAL :: LDEEP, LSHALLOW, LDIAGCONV
LOGICAL :: LSETTADJ, LREFRESH_ALL, LDOWN
REAL(KIND=JPRB) :: OTADJD
REAL(KIND=JPRB) :: OTADJS
INTEGER(KIND=JPIM) :: NSETENS, NIICE
END MODULE YOMCVMNH
