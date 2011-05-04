!==================================================================
MODULE MODI_OL_READ_ATM_CONF_NETCDF
INTERFACE
SUBROUTINE OL_READ_ATM_CONF_NETCDF(HSURF_FILETYPE,              &
                                    PDURATION, PTSTEP_FORC, KNI, &
                                    KYEAR, KMONTH, KDAY, PTIME,  &
                                    PLAT, PLON, PZS,             &
                                    PZREF, PUREF                 ) 
CHARACTER(LEN=6), INTENT(IN)  :: HSURF_FILETYPE
INTEGER,          INTENT(OUT) :: KNI
INTEGER,          INTENT(OUT) :: KYEAR, KMONTH, KDAY
REAL,             INTENT(OUT) :: PDURATION,PTSTEP_FORC
REAL,             INTENT(OUT) :: PTIME
REAL, DIMENSION(:),  POINTER  :: PLAT, PLON
REAL, DIMENSION(:),  POINTER  :: PZS
REAL, DIMENSION(:),  POINTER  :: PZREF, PUREF
END SUBROUTINE OL_READ_ATM_CONF_NETCDF
END INTERFACE
END MODULE MODI_OL_READ_ATM_CONF_NETCDF
!==================================================================
SUBROUTINE OL_READ_ATM_CONF_NETCDF(HSURF_FILETYPE,              &
                                    PDURATION, PTSTEP_FORC, KNI, &
                                    KYEAR, KMONTH, KDAY, PTIME,  &
                                    PLAT, PLON, PZS,             &
                                    PZREF, PUREF                 ) 
!
!==================================================================
!!****  *OL_READ_ATM_CONF* - Initialization routine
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
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	F. Habets   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      Modified by P. Le Moigne (04/2005): cleaning and checking
!!      Modified by P. Le Moigne (04/2006): init_io_surf for nature
!!                  with GTMSK to read dimensions.
!==================================================================
USE MODI_READ_SURF
USE MODI_GET_LUOUT
USE MODD_TYPE_DATE_SURF
!==================================================================
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
CHARACTER(LEN=6), INTENT(IN)  :: HSURF_FILETYPE
INTEGER,          INTENT(OUT) :: KNI
INTEGER,          INTENT(OUT) :: KYEAR, KMONTH, KDAY
REAL,             INTENT(OUT) :: PDURATION,PTSTEP_FORC
REAL,             INTENT(OUT) :: PTIME
REAL, DIMENSION(:),  POINTER  :: PLAT, PLON
REAL, DIMENSION(:),  POINTER  :: PZS 
REAL, DIMENSION(:),  POINTER  :: PZREF, PUREF
!
INTEGER                       :: IYEAR, IMONTH, IDAY
REAL                          :: ZTIME
INTEGER                       :: IRET, INB_FORC
INTEGER                       :: INI
INTEGER                       :: ILUOUT
TYPE (DATE_TIME)              :: TTIME
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!==================================================================
!
!*      0.    IO initialization
!
IF (LHOOK) CALL DR_HOOK('MODI_OL_READ_ATM_CONF_NETCDF:OL_READ_ATM_CONF_NETCDF',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HSURF_FILETYPE,ILUOUT)
!
!*      1.    Read parameters from netcdf forcing file
!
CALL INIT_IO_SURF_n('OFFLIN','FULL  ','SURF  ','READ ')
!
CALL READ_SURF('OFFLIN','NB_TIMESTP'      ,INB_FORC      ,IRET)
CALL READ_SURF('OFFLIN','FORC_TIME_STEP'  ,PTSTEP_FORC   ,IRET)
!
CALL END_IO_SURF_n('OFFLIN')
!
PDURATION = ( INB_FORC - 1 ) * PTSTEP_FORC
!
!*      2.    Read full grid dimension and date
!
CALL INIT_IO_SURF_n(HSURF_FILETYPE,'FULL  ','SURF  ','READ ')
!
CALL READ_SURF(HSURF_FILETYPE,'DIM_FULL',KNI,IRET)
CALL READ_SURF(HSURF_FILETYPE,'DTCUR',TTIME,IRET)
!
KYEAR  = TTIME%TDATE%YEAR
KMONTH = TTIME%TDATE%MONTH
KDAY   = TTIME%TDATE%DAY
PTIME  = TTIME%TIME
!
CALL END_IO_SURF_n(HSURF_FILETYPE)
!
!
!*      5.    Geographical initialization
!
ALLOCATE(PLON(KNI))
ALLOCATE(PLAT(KNI))
ALLOCATE(PZS(KNI))
ALLOCATE(PZREF(KNI))
ALLOCATE(PUREF(KNI))
!
CALL READ_SURF('OFFLIN','LAT',PLAT,IRET)
CALL READ_SURF('OFFLIN','LON',PLON,IRET)
CALL READ_SURF('OFFLIN','ZS',PZS,IRET)
CALL READ_SURF('OFFLIN','ZREF',PZREF,IRET)
CALL READ_SURF('OFFLIN','UREF',PUREF,IRET)
!
!*      6.    Check the consistency
!
!
!  check size of full domain
CALL READ_SURF('OFFLIN','DIM_FULL',INI,IRET)
!
IF (KNI /= INI) THEN
   WRITE(ILUOUT,*)' NUMBER OF GRID POINTS INCONSISTENCY: ',KNI,'/',INI
   CALL ABOR1_SFX('OL_READ_ATM_CONF_NETCDF: NUMBER OF GRID POINTS INCONSISTENCY')
ENDIF
!
!  check date and time
CALL READ_SURF('OFFLIN','DTCUR',TTIME,IRET)
!
IYEAR  = TTIME%TDATE%YEAR
IMONTH = TTIME%TDATE%MONTH
IDAY   = TTIME%TDATE%DAY
ZTIME  = TTIME%TIME
!
IF ( (KYEAR /= IYEAR) .OR. (KMONTH /= IMONTH) .OR. (KDAY /= IDAY) ) THEN
   WRITE(ILUOUT,*)' DATE INCONSISTANCY: ',KYEAR,KMONTH,KDAY,'/',IYEAR,IMONTH,IDAY
   CALL ABOR1_SFX('OL_READ_ATM_CONF_NETCDF: DATE INCONSISTENCY')
ENDIF
!
IF ( PTIME /= ZTIME ) THEN
   WRITE(ILUOUT,*)' TIME INCONSISTANCY: ',PTIME,'/',ZTIME
   CALL ABOR1_SFX('OL_READ_ATM_CONF_NETCDF: TIME INCONSISTENCY')
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_OL_READ_ATM_CONF_NETCDF:OL_READ_ATM_CONF_NETCDF',1,ZHOOK_HANDLE)
!
!
!==================================================================
!
END SUBROUTINE OL_READ_ATM_CONF_NETCDF

