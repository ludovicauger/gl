!     ######spl
      SUBROUTINE READ_SURFC0_ARO(HREC,HFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!!     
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
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!      A.Alias  05/2008 add reading FA file (ARPEGE)
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, CFILE, NLUOUT, NMASDEV, CFILETYPE
USE MODD_CONF,               ONLY : LCARTESIAN, CPROGRAM
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC      ! name of the article to be read
CHARACTER(LEN=40),  INTENT(OUT) :: HFIELD    ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP     ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT  ! comment
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IRESP          ! return code
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
CHARACTER(LEN=8) :: CGROUND
!
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ARO',0,ZHOOK_HANDLE)
KRESP = 0
!
IF (CFILETYPE=='LFI') THEN
!
  IF (HREC=='SNOW_VEG_TYPE'.AND.NMASDEV<46) THEN
    HFIELD='D95'
  ELSE IF (HREC=='SNOW_ROAD_TYPE'.AND.NMASDEV<46) THEN
    HFIELD='1-L'
  ELSE IF (HREC=='SNOW_ROOF_TYPE'.AND.NMASDEV<46) THEN
    HFIELD='1-L'
  ELSE IF (HREC=='PHOTO'.AND.NMASDEV<46) THEN
    HFIELD='NON'
  ELSE IF (HREC=='GRID_TYPE'.AND.NMASDEV<46) THEN
    IF (LCARTESIAN) THEN
      HFIELD="CARTESIAN "
    ELSE
      HFIELD='CONF PROJ '
    END IF
  ELSE IF ( HREC=='ISBA  ' .AND.NMASDEV<46) THEN
    HFIELD = '3-L'
  ELSE IF ( (HREC=='NATURE'.OR.HREC=='SEA   '.OR.HREC=='WATER ' &
              .OR.HREC=='TOWN  ') .AND.NMASDEV<46) THEN
!
       CGROUND='ISBA'
       IF(HREC=='SEA   ') HFIELD ='SEAFLX'
       IF(HREC=='WATER ') HFIELD ='WATFLX'
       IF(HREC=='NATURE') HFIELD ='ISBA  '
       IF(HREC=='TOWN  ') HFIELD ='TEB   '
!
  ELSE
!
   CALL FMREAD(CFILE,HREC,COUT,ILEN,HFIELD,IGRID,ILENCH,HCOMMENT,KRESP)

  ENDIF
!
!-------------------------------------------------------------------------------
ELSEIF (CFILETYPE=='FA') THEN
  CALL READ_SURFC0_FA(HREC,HFIELD,KRESP,HCOMMENT)
END IF
!
!----------------------------------------------------------------------------
CALL ERROR_READ(NLUOUT,HREC,KRESP)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFC0_ARO
