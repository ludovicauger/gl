!#################################
MODULE MODI_READ_GRIB
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!#################################
  INTERFACE
    SUBROUTINE READ_GRIB(HGRIB,KLUOUT,KPARAM,KRET,          &
                         KSEC1,KSEC2,PSEC2,KNI,PDOUT,       &
                         KLTYPE,KLEV1,KLEV2                 )
 CHARACTER(LEN=*),                   INTENT(IN)    :: HGRIB  ! Grib file name
 INTEGER,                            INTENT(IN)    :: KLUOUT ! logical unit of output listing
 INTEGER,                            INTENT(IN)    :: KPARAM ! Parameter to read
 INTEGER,                            INTENT(OUT)   :: KRET   ! Result
 INTEGER, OPTIONAL, DIMENSION(1024), INTENT(OUT)   :: KSEC1  ! These are parameters to pass
 INTEGER, OPTIONAL, DIMENSION(1024), INTENT(OUT)   :: KSEC2  ! to each call (used to avoid
 REAL,    OPTIONAL, DIMENSION(512),  INTENT(OUT)   :: PSEC2  ! making calculations twice)
 INTEGER, OPTIONAL,                  INTENT(IN)    :: KNI    ! Number of input points
 REAL,    OPTIONAL, DIMENSION(:),    POINTER       :: PDOUT  ! Output datas
 INTEGER, OPTIONAL,                  INTENT(INOUT) :: KLTYPE ! type of level (Grib code table 3)
 INTEGER, OPTIONAL,                  INTENT(INOUT) :: KLEV1  ! level definition
 INTEGER, OPTIONAL,                  INTENT(INOUT) :: KLEV2  ! level definition
    END SUBROUTINE READ_GRIB
  END INTERFACE
END MODULE MODI_READ_GRIB
!
!     ##########################################################################
    SUBROUTINE READ_GRIB(HGRIB,KLUOUT,KPARAM,KRET,          &
                         KSEC1,KSEC2,PSEC2,KNI,PDOUT,       &
                         KLTYPE,KLEV1,KLEV2                 )
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################################################################
!!****  *READ_GRIB* - Read a grib field & performs interpolation (optional)
!!
!!    PURPOSE
!!    -------
!!
!!    Searchs & reads a field in a grib file. Returns the field or an interpolated
!!    one.
!!
!!    METHOD
!!    ------
!!
!!   The field to read is defined by :
!!    . its number (required),
!!    . its level type (may be set to -1 to accept any type),
!!    . its level id 1 (may be set to -1 to accept any value),
!!    . its level id 2 (may be set to -1 to accept any value).
!!   If '-1' values are used, the routine returns the founded values.
!!
!!
!!   EXTERNAL
!!   --------
!!   
!!   subroutine PBOPEN        : open a grib file
!!   subroutine PBGRIB        : read datas from a grib file
!!   subroutine PBCLOSE       : close a gribfile
!!   subroutine GRIBEX        : decodes grib data
!!
!!   IMPLICIT ARGUMENTS
!!   ------------------
!!
!!   REFERENCE
!!   ---------
!!
!!   This routine is based on books describing the Grib file format :
!!     'Encoding and Decoding Grib data', John D.Chambers(ECMWF), October 1995
!!     'Accessing GRIB and BUFR data', John D.Chambers(ECMWF), May 1994
!!     'A guide to Grib' Edition 1, John D.Stackpole(NOAA), March 1994
!!
!!   AUTHOR
!!   ------
!!
!!   V.Bousquet
!!
!!   MODIFICATIONS
!!   -------------
!!
!!   Original       07/01/1999
!!
!!   Modification 06/2003 (V. Masson) simplification for externalization
!!   Modification 11/2005 (I. Mallet) increase JPACK to read CEP files 
!!                                    from cy29r1 (24bits coding)
!!   Modification 03/2006 (I. Mallet) increase JPACK to read CEP files 
!!-----------------------------------------------------------------------------------
!
! 0. DECLARATIONS
! ---------------
!
!
IMPLICIT NONE
!
! 0.1. Declaration of arguments
! -----------------------------
 CHARACTER(LEN=*),                   INTENT(IN)    :: HGRIB  ! Grib file name
 INTEGER,                            INTENT(IN)    :: KLUOUT ! logical unit of output listing
 INTEGER,                            INTENT(IN)    :: KPARAM ! Parameter to read
 INTEGER,                            INTENT(OUT)   :: KRET   ! Result
 INTEGER, OPTIONAL, DIMENSION(1024), INTENT(OUT)   :: KSEC1  ! These are parameters to pass
 INTEGER, OPTIONAL, DIMENSION(1024), INTENT(OUT)   :: KSEC2  ! to each call (used to avoid
 REAL,    OPTIONAL, DIMENSION(512),  INTENT(OUT)   :: PSEC2  ! making calculations twice)
 INTEGER, OPTIONAL,                  INTENT(IN)    :: KNI    ! Number of input points
 REAL,    OPTIONAL, DIMENSION(:),    POINTER       :: PDOUT  ! Output datas
 INTEGER, OPTIONAL,                  INTENT(INOUT) :: KLTYPE ! type of level (Grib code table 3)
 INTEGER, OPTIONAL,                  INTENT(INOUT) :: KLEV1  ! level definition
 INTEGER, OPTIONAL,                  INTENT(INOUT) :: KLEV2  ! level definition
! 
! 0.2. Declaration of local variables
! -----------------------------------
! Variable involved in the task of reading the grib file
INTEGER                            :: JPACK     ! Size of the different buffer arrays
PARAMETER (JPACK=2800000)                       ! used to store the Grib informations
INTEGER, DIMENSION (2)             :: ISEC0     ! Grib section 0 : 
INTEGER, DIMENSION (1024)          :: ISEC1     ! Grib section 1 : product definition
INTEGER, DIMENSION (1024)          :: ISEC2     ! Grib section 2 : grid definition
REAL,    DIMENSION (512)           :: ZSEC2     !  | real values of section 2
INTEGER, DIMENSION (2)             :: ISEC3     ! Grib section 3 : missing fields
REAL,    DIMENSION (2)             :: ZSEC3     !  | real values of section 3
INTEGER, DIMENSION (512)           :: ISEC4     ! Grib section 4 : field datas
REAL,    DIMENSION (JPACK*4)       :: ZSEC4     !  | real values of section 4
INTEGER                            :: IRET      ! Return code from subroutines
INTEGER,DIMENSION(8)               :: IUNIT     ! Unit number attached to the file
INTEGER,DIMENSION(JPACK)           :: IBUFFER   ! Input buffer
INTEGER                            :: IDUMMY    ! Dummy variable (not used)
!
! Local variables
INTEGER                            :: IFOUND    ! Number of correct parameters
INTEGER                            :: IINLA     ! Number of points along a meridian
INTEGER, DIMENSION(:), ALLOCATABLE :: IINLO     ! Number of points along a parallel
INTEGER                            :: JLOOP1    ! Dummy counter
!
!-----------------------------------------------------------------------------------
!
!
!* 1. Search for the wanted field
!--------------------------------
!
!
! 1.1 Open the file
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_GRIB',0,ZHOOK_HANDLE)
CALL PBOPEN(IUNIT,HGRIB,'R',IRET)
IF (IRET /= 0) THEN
  CALL ABOR1_SFX('READ_GRIB: ERROR WHEN OPENING THE GRIB FILE '//HGRIB)
END IF
!
! 1.2 Browse the entire file for the wanted field
!
! IFOUND is equal to the number of correct parameters between these four :
!  . field identifier
!  . field level type
!  . field level parameter 1
!  . field level parameter 2
IFOUND = 0
ISEC1(:) = 0
ISEC2(:) = 0
ZSEC2(:) = 0.
ISEC3(:) = 0
ZSEC3(:) = 0.
DO WHILE (IFOUND < 4)
  IFOUND = 0
  ! GRIBEX library function - read grib data from a file
  CALL PBGRIB(IUNIT,IBUFFER,JPACK,IDUMMY,IRET)
  IF (IRET == -1) THEN
    ! End of file reached
    IFOUND = 100
 ELSE
    IF (IRET /= 0) THEN
      CALL ABOR1_SFX('READ_GRIB: ERROR WHEN READING THE GRIB FILE '//HGRIB)
   END IF
    ! GRIBEX library function - decode grib header
    CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4, &
                ZSEC4,JPACK*4,IBUFFER,JPACK,IDUMMY,'I',IRET)
    IF (IRET >   0) THEN
      WRITE (KLUOUT,'(A)')' | Error encountered in the Grib file, skipping field'
   ELSE IF (IRET == -6) THEN
      WRITE (KLUOUT,'(A)')' | ECMWF pseudo-Grib data encountered, skipping field' 
   ELSE
      IF (ISEC1(6)==KPARAM) IFOUND = 1
      IF (PRESENT(KLTYPE)) THEN
        IF ((ISEC1(7)==KLTYPE).OR.(-1==KLTYPE)) IFOUND = IFOUND + 1
     ELSE
        IFOUND = IFOUND + 1
     END IF
     IF (PRESENT(KLEV1)) THEN
        IF ((ISEC1(8)==KLEV1).OR.(-1== KLEV1)) IFOUND = IFOUND + 1
     ELSE
        IFOUND = IFOUND + 1
     END IF
     IF (PRESENT(KLEV2)) THEN
        IF ((ISEC1(9)==KLEV2).OR.(-1== KLEV2)) IFOUND = IFOUND + 1
     ELSE
        IFOUND = IFOUND + 1
     END IF
  END IF
  END IF
END DO
!

IF (IFOUND==4) THEN

! Stores the parameters of the found field
IF (PRESENT(KLTYPE))  KLTYPE = ISEC1(7)
IF (PRESENT(KLEV1))   KLEV1 = ISEC1(8)
IF (PRESENT(KLEV2))   KLEV2 = ISEC1(9)

IF (PRESENT(KSEC1)) KSEC1 = ISEC1
IF (PRESENT(KSEC2)) KSEC2 = ISEC2
IF (PRESENT(PSEC2)) PSEC2 = ZSEC2
!-----------------------------------------------------------------------------------
!
!* 3. Read field
!---------------
!
IF (PRESENT(KNI) .AND. PRESENT(PDOUT)) THEN

!
! Stores the parameters of the found field
   IF (PRESENT(KLTYPE)) KLTYPE = ISEC1(7)
   IF (PRESENT(KLEV1 )) KLEV1 = ISEC1(8)
   IF (PRESENT(KLEV2 )) KLEV2 = ISEC1(9)
!
! GRIBEX library function - decode field
    CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4, &
                ZSEC4,JPACK*4,IBUFFER,JPACK,IDUMMY,'D',IRET)

! Stores datas
    ALLOCATE (PDOUT(KNI))
    PDOUT(1:KNI)=ZSEC4(1:KNI)
 END IF
! a return value of 0 means success
    KRET = 0
!
ELSE
! return value = 1 : field not found
    KRET = 1
END IF
! 
!-----------------------------------------------------------------------------------
!
!* 4. Closes file
!----------------
!
CALL PBCLOSE(IUNIT,IRET)
IF (IRET /= 0) THEN
  WRITE (KLUOUT,'(3A,I10)') ' -> Error closing the grib file ',HGRIB, &
                             ', error code ', IRET
END IF
!
!-----------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE READ_GRIB
