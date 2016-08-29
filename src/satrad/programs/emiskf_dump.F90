!**** *EMISKF_DUMP*
!
!     Purpose.
!     --------
!       This program writes out the results of the Kalman filter
!       altas for a given frequency, polarisation and zenith angle.
!
!     Author.
!     -------
!        Niels BORMANN  *ECMWF*
!
!     Modifications.
!     --------------
!        Original : 08-02-10



PROGRAM EMISKF_DUMP

USE PARKIND1, ONLY: JPIM, JPRB
USE MOD_EMISKF, ONLY: EMISKF
USE MOD_KFGRID, ONLY: KFGRID_TYPE
USE YOMANCS

IMPLICIT NONE

INTEGER (KIND=JPIM), PARAMETER :: MXPOL=2
INTEGER (KIND=JPIM), PARAMETER :: MXZEN=100
INTEGER (KIND=JPIM), PARAMETER :: LUN=15

INTEGER (KIND=JPIM) :: I
REAL (KIND=JPRB)    :: FREQUENCY
CHARACTER(LEN=2)    :: POLARISATION(MXPOL)
REAL (KIND=JPRB)    :: ZENITH(MXZEN)
REAL (KIND=JPRB)    :: LON, LAT
INTEGER (KIND=JPIM) :: NPOL, NZEN
INTEGER (KIND=JPIM) :: ILAT, ILON, IPOL, IZEN
REAL (KIND=JPRB)    :: EMIS
REAL (KIND=JPRB), ALLOCATABLE :: Y (:)
REAL (KIND=JPRB), ALLOCATABLE :: Y_ERR (:,:)
REAL (KIND=JPRB), ALLOCATABLE :: H (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE :: EMISCHAN(:)
LOGICAL :: ERR
TYPE (KFGRID_TYPE), POINTER :: KF

CHARACTER(LEN=256) :: COUTPUT

NAMELIST /input/ FREQUENCY, POLARISATION, ZENITH, COUTPUT

!==============================================

! Defaults

FREQUENCY = -999.0_JPRB
POLARISATION = ""
ZENITH  = -999.0_JPRB
COUTPUT = 'emiskf_dump.dat'

! Read namelist

OPEN(Unit = lun, File = 'emiskf_dump.inp', Form = 'FORMATTED', &
     Status = 'OLD')
READ(lun,input)
CLOSE(lun)

NPOL = COUNT(POLARISATION /= "")
NZEN  = COUNT(ZENITH /= -999.0_JPRB)

PRINT*, 'Read namelist'
PRINT*, 'Frequency: ',FREQUENCY
PRINT*, 'Polarisation: ',POLARISATION(1:NPOL)
PRINT*, 'Zenith: ',ZENITH(1:NZEN)

! initialize atlas module

CALL EMISKF_INIT (-1,2,3,.FALSE.,1)

! Load atlas

EMISKF%NKF = 1
ALLOCATE(EMISKF%FREQUENCY(EMISKF%NKF))
EMISKF%FREQUENCY(1) = FREQUENCY

CALL EMISKF_INIT_ATLAS

! Predict error covariances

CALL EMISKF_PREDICT

! Dump out atlas values

OPEN(Unit = lun, File = coutput, Form = 'FORMATTED', Status = 'UNKNOWN')

WRITE(lun, '(A)') 'lon lat freq pol zenith emis emis_err'

DO IPOL = 1, NPOL

  KF => EMISKF%KF(1)

  ALLOCATE (H (KF%M,KF%N))
  ALLOCATE (Y (KF%M))
  ALLOCATE (Y_ERR (KF%M,KF%M))

  DO ILON=1, KF%NX
    LON=KF%MINX + ILON*KF%DX - KF%DX/2.
    DO ILAT=1, KF%NY
      LAT=KF%MINY + ILAT*KF%DY - KF%DY/2.

      DO IZEN = 1, NZEN
        CALL EMISKF_PREP_H (POLARISATION(IPOL), ZENITH(IZEN), &
             KF%M, KF%N, H, ERR)
        IF(.NOT. ERR)THEN
          CALL KFGRID_GET (KF, LON, LAT, H, Y, Y_ERR)
          IF(ANY(Y /= RMDI))THEN
            DO I = 1, KF%M
              WRITE(lun,'(2(f7.2,1x),f3.0,1x,A,1x,f7.2,1x,f8.5,1x,100(e13.5,1x))') &
                LON, LAT, FREQUENCY,TRIM(POLARISATION(IPOL)), ZENITH(IZEN), Y, SQRT(Y_ERR(I,I))
            ENDDO
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  DEALLOCATE(H, Y, Y_ERR)
ENDDO
CLOSE(lun)

END PROGRAM
