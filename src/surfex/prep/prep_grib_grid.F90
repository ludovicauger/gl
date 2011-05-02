!     #################################
      MODULE MODI_PREP_GRIB_GRID
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################
INTERFACE
SUBROUTINE PREP_GRIB_GRID(HGRIB,KLUOUT,HINMODEL,HGRIDTYPE,TPTIME_GRIB)
!
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=28),INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,          INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6), INTENT(OUT)   :: HINMODEL  ! Grib originating model
CHARACTER(LEN=10), INTENT(OUT)  :: HGRIDTYPE ! Grid type
TYPE (DATE_TIME)                :: TPTIME_GRIB    ! current date and time

END SUBROUTINE PREP_GRIB_GRID
!
END INTERFACE
END MODULE MODI_PREP_GRIB_GRID
!     ##########################################################################
      SUBROUTINE PREP_GRIB_GRID(HGRIB,KLUOUT,HINMODEL,HGRIDTYPE,TPTIME_GRIB)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################################################################
!
!!****  *PREP_GRIB_GRID* - reads GRIB grid.
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      V. Masson (from read_all_data_grib_case)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original   06/2003
!-------------------------------------------------------------------------------
!
!*      0. DECLARATIONS
!          ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODI_READ_GRIB
!
USE MODD_GRID_ROTLATLON
USE MODD_GRID_GAUSS, ONLY : XILA1, XILO1, XILA2, XILO2, NINLA, NINLO, NILEN, LROTPOLE, XCOEF, XLAP, XLOP
USE MODD_GRID_AROME, ONLY : XX, XY, NX, NY, XLAT0, XLON0, XLATOR, XLONOR, XRPK, XBETA
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF, NUNDEF
USE MODD_CSTS,       ONLY : XPI
!
IMPLICIT NONE
!
!* 0.1. Declaration of arguments
!       ------------------------
!
CHARACTER(LEN=28),INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,          INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6), INTENT(OUT)   :: HINMODEL  ! Grib originating model
CHARACTER(LEN=10), INTENT(OUT)  :: HGRIDTYPE ! Grid type
TYPE (DATE_TIME)                :: TPTIME_GRIB    ! current date and time

!
!* 0.2 Declaration of local variables
!      ------------------------------
! General purpose variables
INTEGER                            :: IRET          ! Return code from subroutines
!
! Variable involved in the task of reading the grib file
INTEGER                            :: IPAR          ! Parameter identifier
INTEGER                            :: ITYP          ! type of level (Grib code table 3)
INTEGER                            :: ILEV1         ! level definition
INTEGER                            :: ILEV2         ! level definition
INTEGER, DIMENSION (1024)          :: ISEC1         ! Grib section 1 : product def.
INTEGER, DIMENSION(1024)           :: ISEC2         !
 REAL,   DIMENSION(512)            :: ZSEC2         ! 
!
! Grib Grid definition variables
INTEGER                            :: JLOOP1        ! Dummy counter
!
!---------------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_GRIB_GRID',0,ZHOOK_HANDLE)
WRITE (KLUOUT,'(A)') ' -- Grib reader started'
!
! Reset the values of grid definition section. These datas are used to avoid computing
! the projection of the grib grid on Meso-NH domain for each field. The routine wich
! performs the projection (READ_GRIB_FIELD) compares these parameters to the
! defintion of the field being proceed to know if projection is needed.
ISEC1(:) = 0
ISEC2(:) = 0
ZSEC2(:) = 0.
! 
!---------------------------------------------------------------------------------------
!* 1.  Read orography
!---------------------------------------------------------------------------------------
!
! Try to read the field in one of the possible ID.
!ITYP  = -1
!ILEV1 = -1
!ILEV2 = -1
!
IPAR = 129    ! CEP case  (or perhaps isba variable at Meteo-France)
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,              &
               KSEC1=ISEC1,KSEC2=ISEC2,PSEC2=ZSEC2 )
!               KLTYPE=ITYP,KLEV1=ILEV1,KLEV2=ILEV2              )
IF (IRET /= 0) THEN
  IPAR = 8    ! Arpege case
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,              &
               KSEC1=ISEC1,KSEC2=ISEC2,PSEC2=ZSEC2 )
!               KLTYPE=ITYP,KLEV1=ILEV1,KLEV2=ILEV2              )
END IF
IF (IRET /= 0) THEN
  IPAR = 6    ! Aladin case
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,              &
               KSEC1=ISEC1,KSEC2=ISEC2,PSEC2=ZSEC2 )
!               KLTYPE=ITYP,KLEV1=ILEV1,KLEV2=ILEV2              )
END IF
IF (IRET /= 0) THEN
  CALL ABOR1_SFX('PREP_GRIB_GRID: NO DEFINITION OF GRIB GRID (OROGRAPHY MISSING)')
END IF
!
!---------------------------------------------------------------------------------------
!* 2.  Fix originating center
!---------------------------------------------------------------------------------------
!
SELECT CASE (ISEC1(2))

  CASE (82,96)
    WRITE (KLUOUT,'(A)') &
        ' | Grib file from HIRLAM'
    HINMODEL='HIRLAM'

  CASE (98)
    WRITE (KLUOUT,'(A)') &
        ' | Grib file from European Center for Medium-range Weather Forecast'
    HINMODEL='ECMWF '
    
  CASE (85)
    IF (ISEC2(1)==3) THEN
      WRITE (KLUOUT,'(A)') ' | Grib file from French Weather Service - Aladin model'
      HINMODEL='ALADIN'
    ELSE IF (ISEC2(1)==34) THEN
      WRITE (KLUOUT,'(A)') ' | Grib file from French Weather Service - Arpege model'
      HINMODEL='ARPEGE'
    ELSE IF (ISEC2(1)==4) THEN
      WRITE (KLUOUT,'(A)') ' | Grib file from French Weather Service - Arpege model'
      WRITE (KLUOUT,'(A)') 'but same grid as ECMWF model (unstretched)'
      HINMODEL='ARPEGE'
    ELSE IF (ISEC2(1)==0) THEN
      WRITE (KLUOUT,'(A)') ' | Grib file from French Weather Service - Mocage model'
      HINMODEL='MOCAGE'
    ELSE IF (ISEC2(1)==1) THEN
      WRITE (KLUOUT,'(A)') ' | Grib file from French Weather Service - Aladin Reunion model'
      HINMODEL='ALADIN'
    ENDIF

  CASE DEFAULT
    CALL ABOR1_SFX('PREP_GRIB_GRID: GRIB FILE FORMAT NOT SUPPORTED')

END SELECT
!
!---------------------------------------------------------------------------------------
!* 3. Number of points
!---------------------------------------------------------------------------------------
!
NX    = NUNDEF
NY    = NUNDEF
NINLA = NUNDEF
NILEN = NUNDEF
IF (ALLOCATED(NINLO)) DEALLOCATE(NINLO)
!
SELECT CASE (ISEC2(1))

     CASE (1,3)
     ! 3.1 Lambert conformal projection (ALADIN files)
     ! or Mercator projection (ALADIN REUNION files)
       NY = ISEC2(3) 
       NX = ISEC2(2)
       NNI= NX * NY
     !
     !
     CASE (0,4,34)
     ! 3.2 Usual or Gaussian lat,lon grid (ECMWF files)
     !
       NINLA  = ISEC2(3)
       ALLOCATE (NINLO(NINLA))
       IF (ISEC2(17) == 1) THEN
         NILEN = 0
         NINLO(1:NINLA) = ISEC2(23:22+NINLA)
         DO JLOOP1=1 ,NINLA
           NILEN = NILEN + NINLO(JLOOP1)
         ENDDO
       ELSE
         NINLO(1:NINLA) = ISEC2(2)
         NILEN          = NINLA * ISEC2(2)
       ENDIF
       NNI = NILEN
     CASE (10)
       NRY = ISEC2(3) 
       NRX = ISEC2(2)
       NNI = NRX * NRY
     CASE DEFAULT
       CALL ABOR1_SFX('PREP_GRIB_GRID: GRID PROJECTION NOT SUPPORTED')
     !
END SELECT
!
!---------------------------------------------------------------------------------------
!* 4.  Updates grid information
!---------------------------------------------------------------------------------------
!
XX    = XUNDEF
XY    = XUNDEF
XILA1 = XUNDEF
XILO1 = XUNDEF
XILA2 = XUNDEF
XILO2 = XUNDEF
LROTPOLE = .FALSE.
XCOEF = XUNDEF
XLAP  = XUNDEF
XLOP  = XUNDEF
!   
SELECT CASE (ISEC2(1))

     CASE (3)  
     ! 4.1 Lambert conformal projection (ALADIN files)
     !
       HGRIDTYPE='AROME     '
       XY = (ISEC2(3)-1)*ISEC2(10)
       XX = (ISEC2(2)-1)*ISEC2(9)
       
       XLAT0 = ISEC2(14) / 1000.
       XLON0 = ISEC2(7)  / 1000.
       IF (XLON0 > 180.) XLON0 = XLON0 - 360.
       XLATOR= ISEC2(4)  / 1000.
       XLONOR= ISEC2(5)  / 1000.
       IF (XLONOR > 180.) XLONOR = XLONOR - 360.

       XRPK  = SIN(XLAT0/180.*XPI)
       XBETA = 0.
     !
     CASE (0,4)
     ! 4.2 Usual or Gaussian lat,lon grid (ECMWF files)
     !     No projection - just stores the grid definition
     !
       HGRIDTYPE='GAUSS     '
       XILA1 = ISEC2(4) / 1000.
       XILO1 = ISEC2(5) / 1000.
       XILA2 = ISEC2(7) / 1000.
       XILO2 = ISEC2(8) / 1000.

       LROTPOLE = .FALSE.
     !
     CASE (10)
     !
     ! 4.2.5 Rotated lat/lon grid (HIRLAM)
     !
       HGRIDTYPE='ROTLATLON '
       IF (ISEC2(11) == 0 ) THEN
          XRILA1 = ISEC2(7) / 1000.
          XRILO1 = ISEC2(5) / 1000.
          XRILA2 = ISEC2(4) / 1000.
          XRILO2 = ISEC2(8) / 1000.
       ELSE
          XRILA1 = ISEC2(4) / 1000.
          XRILO1 = ISEC2(5) / 1000.
          XRILA2 = ISEC2(7) / 1000.
          XRILO2 = ISEC2(8) / 1000.
       ENDIF
       XRLAP  = ISEC2(13)/1000.
       XRLOP  = ISEC2(14)/1000.
       XRDX   = FLOAT(ISEC2( 9))*.001
       XRDY   = FLOAT(ISEC2(10))*.001

       WRITE(KLUOUT,*)'XRILA1,XRILO1',XRILA1,XRILO1
       WRITE(KLUOUT,*)'XRILA2,XRILO2',XRILA2,XRILO2
       WRITE(KLUOUT,*)'XRLAP,XRLOP',XRLAP,XRLOP
       WRITE(KLUOUT,*)'XRDX,XRDY',XRDX,XRDY
     !
     CASE (34)
     ! 4.3 Stretched lat,lon grid (Arpege files)
     !
       HGRIDTYPE='GAUSS     '
       XILA1 = ISEC2(4) / 1000.
       XILO1 = ISEC2(5) / 1000.
       XILA2 = ISEC2(7) / 1000.
       XILO2 = ISEC2(8) / 1000.

       LROTPOLE = .TRUE.
       XCOEF = ZSEC2(2)
       XLAP  = ISEC2(15)/1000.
       XLOP  = ISEC2(16)/1000.
     !
     
     CASE (1)  
     ! 4.4 Mercator  projection (ALADIN Reunion files)
     !
       HGRIDTYPE='AROME     '
       XY = (ISEC2(3)-1)*ISEC2(14)
       XX = (ISEC2(2)-1)*ISEC2(13)
       
       XLAT0 = ISEC2(9) / 1000.
       XLON0 = 0.
       IF (XLON0 > 180.) XLON0 = XLON0 - 360.
       XLATOR= ISEC2(4)  / 1000.
       XLONOR= ISEC2(5)  / 1000.
       IF (XLONOR > 180.) XLONOR = XLONOR - 360.

       XRPK  = 0.
       XBETA = 0.

     CASE DEFAULT
       WRITE (KLUOUT,'(A)') 'No such projection implemented in prep_grib_grid',ISEC2(1)
       CALL ABOR1_SFX('PREP_GRIB_GRID: UNKNOWN PROJECTION')
     !
END SELECT
!---------------------------------------------------------------------------------------

!---------------------------------------------------------------------------------------
!* 2.4 Read date
!---------------------------------------------------------------------------------------
!
WRITE (KLUOUT,'(A)') ' | Reading date'
!
TPTIME_GRIB%TDATE%YEAR   = ISEC1(10) + 100*(ISEC1(21)-1)
TPTIME_GRIB%TDATE%MONTH  = ISEC1(11)
TPTIME_GRIB%TDATE%DAY    = ISEC1(12)
TPTIME_GRIB%TIME         = ISEC1(13)*3600. + ISEC1(14)*60.
!  
IF ( ISEC1(16)>0 ) THEN
  SELECT CASE (ISEC1(15))       ! Time unit indicator
    CASE (1)                    !hour
      TPTIME_GRIB%TIME   = TPTIME_GRIB%TIME + ISEC1(16)*3600.
    CASE (0)                    !minute
      TPTIME_GRIB%TIME   = TPTIME_GRIB%TIME + ISEC1(16)*60.
  END SELECT
ENDIF

!
IF (LHOOK) CALL DR_HOOK('PREP_GRIB_GRID',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_GRIB_GRID

