!
! Copyright 2011 ECMWF
!
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
!
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Handle geometry for the IFS model

MODULE GEOMETRY_SETUP_MOD

USE PARKIND1     , ONLY : JPIM, JPRB
USE TYPE_GEOMETRY, ONLY : GEOMETRY
USE GEOMETRY_MOD
USE YOMLUN       , ONLY : NULOUT
USE YOMARG       , ONLY : NSUPERSEDE

IMPLICIT NONE
PRIVATE

PUBLIC :: GEOMETRY_SETUP

! ------------------------------------------------------------------------------

CONTAINS

SUBROUTINE GEOMETRY_SETUP(SELF, CDNAM, CDORO)
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULNAM
USE YOMGRIB  , ONLY : NGRBZ
USE YOMCT0   , ONLY : CNMEXP, LECMWF
USE YOMARG   , ONLY : CUNMEXP=>CNMEXP ! TOWIL HACK
USE IOSTREAM_MIX, ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET,&
 & CLOSE_IOSTREAM, CLOSE_IOREQUEST, TYPE_IOSTREAM, TYPE_IOREQUEST
USE INTDYN_MOD,   ONLY : SUINTDYN

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: SELF
CHARACTER(LEN=*), INTENT(IN) :: CDNAM
CHARACTER(LEN=*), INTENT(IN) :: CDORO

INTEGER(KIND=JPIM) :: IGRIB2D(1), IOS
LOGICAL :: LLOPENED
REAL(KIND=JPRB), ALLOCATABLE :: ZSPA2(:,:)
TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! #include "suarg.intfb.h"
#include "sugeometry.intfb.h"
#include "suorog.intfb.h"
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEOMETRY_SETUP',0,ZHOOK_HANDLE)

WRITE(NULOUT,*)'GEOMETRY_SETUP should read orography from ',CDORO

!* Open namelist file
INQUIRE(NULNAM,OPENED=LLOPENED)
IF (LLOPENED) CLOSE(NULNAM)
OPEN(NULNAM,FILE=CDNAM,ACTION='READ',IOSTAT=IOS)
IF (IOS /= 0)&
  & CALL ABOR1("GEOMETRY_MOD:GEOMETRY_SETUP failed to open namelist "//TRIM(CDNAM))

!*    SUARG  reads resolution from initial data
!WRITE(NULOUT,*) '--- Set up command line arguments ------------'
!CALL SUARG

! TOWIL HACK: Reset CNMEXP from NAMARG for 2 resolution tests
!CNMEXP = CUNMEXP
NSUPERSEDE = 0

!*    Initialize some structures used in the adiabatic model or some GP.. routines
WRITE(NULOUT,*) '---- Set up some structures used in the adiabatic model -------'
CALL SUINTDYN

!*    Setup model geometry
WRITE(NULOUT,*) '------ Set up model geometry  ----------------'
CALL SUGEOMETRY(SELF)

!*    Read and initialize the orography, inspired by suspec
WRITE(NULOUT,*) '---- Set up orography --------------',CDORO,'---'
IGRIB2D(1) = NGRBZ
ALLOCATE(ZSPA2(SELF%YRDIM%NSPEC2,1))
ZSPA2 = 0.0_JPRB
IF ( LECMWF ) THEN
  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CDORO),CDMODE='r',KIOMASTER=1)
  CALL SETUP_IOREQUEST(YL_IOREQUEST,'SPECTRAL_FIELDS',LDGRIB=.TRUE.,KGRIB2D=IGRIB2D,KRESOL=SELF%YRDIM%NRESOL)
  CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR2=ZSPA2)
  CALL CLOSE_IOREQUEST(YL_IOREQUEST)
  CALL CLOSE_IOSTREAM(YL_IOSTREAM)
ENDIF
WRITE(NULOUT,'(" OROGRAPHY INITIALISED FROM SPECTRAL INPUT")')
CALL SUOROG(SELF,ZSPA2(:,1))
DEALLOCATE(ZSPA2)

CLOSE(NULNAM)

IF (LHOOK) CALL DR_HOOK('GEOMETRY_MOD:GEOMETRY_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE GEOMETRY_SETUP

END MODULE GEOMETRY_SETUP_MOD
