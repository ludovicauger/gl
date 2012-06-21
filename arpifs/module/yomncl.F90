MODULE YOMNCL

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! ------ CLOUD CHARACTERISTICS FOR SIMPLIFIED SCHEME

! GPCLOUD  : BUFFER FOR CLOUD CHARACTERISTICS - traj.in NL,pert.in TL/AD
!            (cloud fraction, cloud water and cloud ice)
! GPCLOUD5 : BUFFER FOR CLOUD CHARACTERISTICS - trajectory in TL/AD
!            (cloud fraction, cloud water and cloud ice)
! NFGNEWCL : number of (3D) fields in upper air gridpoint to be read
!            from GRIB file at initial time for stat.cloud scheme
! LNCLIN   : .TRUE. IF (A,L,I) grid-point upper air fields to be read
!            on input for new cloud scheme of the linearized model
! LTSAVE   : .TRUE. if regularization coefficients should be saved

REAL(KIND=JPRB),ALLOCATABLE:: GPCLOUD(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPCLOUD5(:,:,:)

INTEGER(KIND=JPIM) :: NFGNEWCL

LOGICAL :: LNCLIN
LOGICAL :: LTSAVE

!     ------------------------------------------------------------------

END MODULE YOMNCL
