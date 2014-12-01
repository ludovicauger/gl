!     ######spl
      SUBROUTINE READ_SURFC0_ARO(HREC,HFIELD,KRESP,HCOMMENT)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK ,   ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READC0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READC0 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!      original                                                     01/08/03
!!      A.Alias      05/2008 add reading FA file (ARPEGE)
!!      P.Marguinaud 07/2010 cache data + cleaning
!!      P.Marguinaud 09/2010 Broadcast small parameters
!!      A.ALias  02/2011 Moved call to error_read
!!      P.Marguinaud 07/2011 Use YSURFEX_CACHE_IN + cleaning
!!      P.Marguinaud 09/2012 Fix bug
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,     ONLY : COUT, CFILE , NLUOUT, NMASDEV, CFILETYPE,      &
                               & NBLOCK, SURFEX_FIELD_BUF_ADD, MYPROC,          &
                               & SURFEX_FIELD_BUF_GET, SURFEX_MPI_XCHG,         &
                               & SURFEX_FIELD_BUF_EXIST, YSURFEX_CACHE_IN,      &
                               & LFMREAD

USE MODD_FROMMPA,          ONLY : LCARTESIAN_MSE
USE MODE_READ_SURF_FA

!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),   INTENT(IN)  :: HREC      ! name of the article to be read
CHARACTER(LEN=40),  INTENT(OUT) :: HFIELD    ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP     ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT  ! comment
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
CHARACTER(LEN=8) :: CGROUND
LOGICAL :: LLNOREAD
!
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ARO',0,ZHOOK_HANDLE)


KRESP = 0

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,HFIELD,HREC)

  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (MYPROC == 1) THEN
  KRESP = 0
  IF (CFILETYPE=='LFI') THEN
  
    IF (NMASDEV < 46) THEN
  
      SELECT CASE (TRIM(HREC))
        CASE ('SNOW_VEG_TYPE')
          HFIELD='D95'
        CASE ('SNOW_ROAD_TYPE')
          HFIELD='1-L'
        CASE ('SNOW_ROOF_TYPE') 
          HFIELD='1-L'
        CASE ('PHOTO') 
          HFIELD='NON'
        CASE ('GRID_TYPE') 
          IF (LCARTESIAN_MSE) THEN
            HFIELD="CARTESIAN "
          ELSE
            HFIELD='CONF PROJ '
          END IF
        CASE ('ISBA')
          HFIELD = '3-L'
        CASE ('NATURE')
          CGROUND='ISBA'
          HFIELD ='ISBA'
        CASE ('SEA')
          CGROUND='ISBA'
          HFIELD ='SEAFLX'
        CASE ('WATER ')
          CGROUND='ISBA'
          HFIELD ='WATFLX'
        CASE ('TOWN')
          CGROUND='ISBA'
          HFIELD ='TEB'
        CASE DEFAULT
          CALL FMREAD(CFILE,HREC,COUT,ILEN,HFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
      END SELECT
  
    ELSE
      CALL FMREAD(CFILE,HREC,COUT,ILEN,HFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
    ENDIF
  
  ELSEIF (CFILETYPE=='FA') THEN

    CALL READ_SURF0_FA(HREC,HFIELD,KRESP,HCOMMENT)

  END IF

  CALL ERROR_READ(NLUOUT,HREC,KRESP)

ENDIF

CALL SURFEX_MPI_XCHG (HFIELD)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,HFIELD,HREC)

IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFC0_ARO

