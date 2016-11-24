SUBROUTINE Aerosol_Detect_Setup

!**** Aerosol detection setup
!        J. Letertre-Danczak  ECMWF 06/10/15   

!     PURPOSE
!     -------
!        Initialise aerosol detection parameters for advanced infrared sounders

!**   INTERFACE
!     ---------
!        aerosol_detect_setup is called from defrun

!     METHOD
!     ------
!        Default values are assigned to the cloud detections setup structure.

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!     06/10/15  Original code.  J. Letertre-Danczak 
!------------------------------------------------------------------------------

USE PARKIND1,  ONLY : JPIM, JPRB
USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
USE YOMLUN,    ONLY : NULOUT, NULUSR3
USE YOMMP0,    ONLY : MYPROC, NPROC 
USE MPL_MODULE,ONLY : MPL_BROADCAST
USE YOMAERDET, ONLY : S__Aerosol_Detect_Setup, &
&                     JP__Min_Sensor_Index,  &
&                     JP__Max_Sensor_Index
USE RTTOV_CONST, ONLY: INST_ID_AIRS,          &
&                      INST_ID_IASI,          &
&                      INST_ID_CRIS


IMPLICIT NONE

! Local variables

CHARACTER(LEN=5)   :: CL__INSTRUMENTNAME
CHARACTER(LEN=15)  :: CL__AEROSOL_DETECTION_FILE

INTEGER(KIND=JPIM)   :: J, J__Sensor      ! Loop variables
INTEGER(KIND=JPIM)   :: IOMASTER, ITAG
INTEGER(KIND=JPIM)   :: INIU1, IOS

REAL(KIND=JPRB)      :: ZHOOK_HANDLE
INTEGER(KIND=JPIM)   :: I__MaxAeroChans

!-----------------------
! Namelist variables 
!-----------------------

INTEGER(KIND=JPIM), PARAMETER :: JP__Max_Bands    =         8_JPIM
INTEGER(KIND=JPIM), PARAMETER :: JP__Max_Aerosol_Chans =  200_JPIM

INTEGER(KIND=JPIM)  :: M__Sensor  
INTEGER(KIND=JPIM) :: N__Num_Aerosol_Tests
INTEGER(KIND=JPIM) :: N__Num_Aerosol_Chans(JP__Max_Bands)
INTEGER(KIND=JPIM) :: N__Aerosol_Chans(JP__Max_Aerosol_Chans,JP__Max_Bands)
REAL(KIND=JPRB)    :: R__Aerosol_TBD(JP__Max_Aerosol_Chans,JP__Max_Bands)
INTEGER(KIND=JPIM) :: N__Mean_Aerosol_Chans ! number of channels to compute the mean

! Buffers used in broadcasting between processing elements.
INTEGER(KIND=JPIM) :: IBUF(4,JP__MAX_BANDS)
REAL(KIND=JPRB)    :: ZBUF(1,JP__MAX_BANDS)
INTEGER(KIND=JPIM) :: III

#include "namaerdet.nam.h"

!============================================================================

IF (LHOOK) CALL DR_HOOK('AEROSOL_DETECT_SETUP',0,ZHOOK_HANDLE)

!============================================================================
!   Loop through sensors setting up aerosol detection
!============================================================================

SensorLoop : DO J__Sensor = JP__Min_Sensor_Index, JP__Max_Sensor_Index

   SELECT CASE (J__Sensor)
      
   CASE(INST_ID_AIRS)
      !====================
      ! Set up AIRS
      !====================

      CL__INSTRUMENTNAME='AIRS'
      CL__AEROSOL_DETECTION_FILE = 'AIRS_AERDET.NL'
  
      N__Num_Aerosol_Tests = 1
      N__Num_Aerosol_Chans(:) = 0
      N__Num_Aerosol_Chans(1:N__Num_Aerosol_Tests) = (/ 4/)
      N__Aerosol_Chans(:,:) = 0
      N__Aerosol_Chans(N__Num_Aerosol_Tests,1:N__Num_Aerosol_Chans(1)) = &
&           (/ 1260, 914, 950, 1301 /)
      N__Mean_Aerosol_Chans = 1
      R__Aerosol_TBD(:,:) = 0.0
      R__Aerosol_TBD(N__Num_Aerosol_Tests,1:2) = (/ -0.7, -2.0 /)

   CASE(INST_ID_IASI)
      !====================
      ! Set up IASI
      !====================

      CL__InstrumentName='IASI'
      CL__AEROSOL_DETECTION_FILE = 'IASI_AERDET.NL'
  
      N__Num_Aerosol_Tests = 1
      N__Num_Aerosol_Chans(:) = 0
      N__Num_Aerosol_Chans(1:N__Num_Aerosol_Tests) = (/ 4 /)
      N__Aerosol_Chans(:,:) = 0
      N__Aerosol_Chans(N__Num_Aerosol_Tests,1:N__Num_Aerosol_Chans(1)) = &
&           (/ 1340, 2348, 1782, 2356 /)
      N__Mean_Aerosol_Chans = 11
      R__Aerosol_TBD(:,:) = 0.0
      R__Aerosol_TBD(N__Num_Aerosol_Tests,1:2) = (/ 0.2, -1.55 /)

   CASE(INST_ID_CRIS)
      !====================
      ! Set up CRIS
      !====================

      CL__InstrumentName='CRIS'
      CL__AEROSOL_DETECTION_FILE = 'CRIS_AERDET.NL'
  
      N__Num_Aerosol_Tests = 1
      N__Num_Aerosol_Chans(:) = 0
      N__Num_Aerosol_Chans(1:N__Num_Aerosol_Tests) = (/ 4 /)
      N__Aerosol_Chans(:,:) = 0
      N__Aerosol_Chans(N__Num_Aerosol_Tests,1:N__Num_Aerosol_Chans(1)) = &
&           (/ 730, 529, 704, 732 /)
      N__Mean_Aerosol_Chans = 5
      R__Aerosol_TBD(:,:) = 0.0
      R__Aerosol_TBD(N__Num_Aerosol_Tests,1:2) = (/ 4.0, -0.5 /)

   CASE DEFAULT
      CYCLE
   END SELECT

   !------------------------------------------------------------------
   ! Open and read file containing aerosol detection setup for the 
   ! current instrument
   !------------------------------------------------------------------
   IOMASTER=1
   MASTERPROCESSOR : IF(MYPROC == IOMASTER) THEN
      INIU1=NULUSR3
      WRITE(NULOUT,*)'READING AEROSOL DETECTION FILE FOR ',CL__InstrumentName
      OPEN(INIU1,STATUS='OLD',FORM='FORMATTED',FILE=CL__AEROSOL_DETECTION_FILE, &
&                   IOSTAT=IOS)
      IF (IOS == 0) THEN
         READ(INIU1,NML=NAMAERDET,IOSTAT=IOS)
         IF (IOS == 0) THEN
            WRITE(NULOUT,*) CL__INSTRUMENTNAME,' AEROSOL DETECTION FILE READ OK'
         ELSE
            WRITE(NULOUT,*)'PROBLEM READING '//CL__InstrumentName//&
&                'AEROSOL DETECTION FILE: Using Default Values'
         ENDIF
         CLOSE(INIU1)
      ELSE
         WRITE(NULOUT,*)'NO '//CL__InstrumentName//&
&              ' AEROSOL DETECTION FILE : Using Default Values'
      ENDIF

      M__SENSOR = J__SENSOR
      
      !------------------------------------------------------------------
      ! Broadcast values if using multiple PEs
      !------------------------------------------------------------------

      IF (NPROC > 1) THEN
         !   Load buffers used in MPL
         IBUF(1,1) = M__SENSOR
         IBUF(1,2) = N__Num_Aerosol_Tests 
         IBUF(1,3) = N__Mean_Aerosol_Chans
         IBUF(2,:) = N__Num_Aerosol_Chans
         IBUF(3,:) = N__Aerosol_Chans(1,:)

         ZBUF(1,:) = R__Aerosol_TBD(1,:)
      ENDIF
      
   ENDIF MASTERPROCESSOR
      
   IF(NPROC > 1) THEN
      ITAG=5555
      CALL MPL_BROADCAST(  &
&          IBUF,           &
&          KROOT=IOMASTER, &
&          KTAG=ITAG,      &
&          CDSTRING='AEROSOL_DETECT_SETUP:')

      ITAG=5556
      CALL MPL_BROADCAST(  &
&          ZBUF,           &
&          KROOT=IOMASTER, &
&          KTAG=ITAG,      &
&          CDSTRING='AEROSOL_DETECT_SETUP:')
      
      !   Unload buffers used in MPL
      M__SENSOR                  = IBUF(1,1)
      N__Num_Aerosol_Tests       = IBUF(1,2)
      N__Mean_Aerosol_Chans      = IBUF(1,3)
      N__Num_Aerosol_Chans       = IBUF(2,:)
      N__Aerosol_Chans(1,:)      = IBUF(3,:) 

      R__Aerosol_TBD(1,:)   = ZBUF(1,:)

      I__MAXAEROCHANS = MAXVAL(N__NUM_AEROSOL_CHANS(:))
      ITAG=5557
      DO III=1,N__NUM_AEROSOL_TESTS
         CALL MPL_BROADCAST(                             &
&               N__AEROSOL_CHANS(III,1:I__MAXAEROCHANS), &
&               KROOT=IOMASTER, KTAG=ITAG,               &
&               CDSTRING='AEROSOL_DETECT_SETUP:')
      ENDDO
   ENDIF

   !------------------------------------------------------------------
   ! Set up the S__Cloud_Detect_Setup structure for current sensor
   !------------------------------------------------------------------

   S__Aerosol_Detect_Setup(J__SENSOR) % M__SENSOR = M__Sensor

   S__Aerosol_Detect_Setup(J__SENSOR) % N__Num_Aerosol_Tests = &
&        N__Num_Aerosol_Tests

   ALLOCATE( S__Aerosol_Detect_Setup(J__SENSOR) % &
&        N__Num_Aerosol_Chans(N__Num_Aerosol_Tests) )

   S__Aerosol_Detect_Setup(J__SENSOR) % N__Num_Aerosol_Chans(:) = &
&        N__Num_Aerosol_Chans(1:N__Num_Aerosol_Tests) 

   ALLOCATE(S__Aerosol_Detect_Setup(J__SENSOR) % N__Aerosol_Chans & 
&            (N__Num_Aerosol_Tests,MAXVAL(N__Num_Aerosol_Chans(:))))

   S__Aerosol_Detect_Setup(J__SENSOR) % N__Aerosol_Chans(:,:) = 0
   DO J = 1, N__Num_Aerosol_Tests
      S__Aerosol_Detect_Setup(J__SENSOR) % &
&          N__Aerosol_Chans(J,1:N__Num_Aerosol_Chans(J)) = &
&          N__Aerosol_Chans(J,1:N__Num_Aerosol_Chans(J))
   ENDDO

   S__Aerosol_Detect_Setup(J__SENSOR) % N__Mean_Aerosol_Chans =  &
&          N__Mean_Aerosol_Chans

   ALLOCATE(S__Aerosol_Detect_Setup(J__SENSOR) % R__Aerosol_TBD & 
&            (N__Num_Aerosol_Tests,MAXVAL(N__Num_Aerosol_Chans(:))))

   S__Aerosol_Detect_Setup(J__SENSOR) % R__Aerosol_TBD(:,:) = 0.0
   DO J = 1, N__Num_Aerosol_Tests
      S__Aerosol_Detect_Setup(J__SENSOR) % &
&          R__Aerosol_TBD(J,1:N__Num_Aerosol_Chans(J)) = &
&          R__Aerosol_TBD(J,1:N__Num_Aerosol_Chans(J))
   ENDDO

ENDDO SensorLoop

IF (LHOOK) CALL DR_HOOK('AEROSOL_DETECT_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE AEROSOL_DETECT_SETUP
