!-------------------------------------------------------------------------------------------------
MODULE MODI_DEF_VAR_NETCDF
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
  INTERFACE
      SUBROUTINE DEF_VAR_NETCDF(KFILE_ID,HNAME,HLONG_NAME,KDIM_ID,HATT_TITLE,HATT_TEXT)

INTEGER,               INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),      INTENT(IN) :: HNAME
CHARACTER(LEN=*),      INTENT(IN) :: HLONG_NAME
INTEGER, DIMENSION(:), INTENT(IN) :: KDIM_ID
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
     END SUBROUTINE DEF_VAR_NETCDF
END INTERFACE
END MODULE MODI_DEF_VAR_NETCDF
!**************************************************************************** 
!-------------------------------------------------------------------------------------------------
      SUBROUTINE DEF_VAR_NETCDF(KFILE_ID,HNAME,HLONG_NAME,KDIM_ID,HATT_TITLE,HATT_TEXT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

USE MODI_HANDLE_ERR
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

INTEGER,               INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),      INTENT(IN) :: HNAME
CHARACTER(LEN=*),      INTENT(IN) :: HLONG_NAME
INTEGER, DIMENSION(:), INTENT(IN) :: KDIM_ID
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
CHARACTER(LEN=50) :: YPAS
INTEGER :: JRET,IVAR_ID,IATT,JATT,ILEN,INDIM
INTEGER, DIMENSION(4) :: IRET
REAL :: ZAVG
!--------------------------------------

! define mode
       REAL(KIND=JPRB) :: ZHOOK_HANDLE
       IF (LHOOK) CALL DR_HOOK('DEF_VAR_NETCDF',0,ZHOOK_HANDLE)
       JRET=NF_REDEF(KFILE_ID) 

!define variables in the netcdf file
       INDIM=SIZE(KDIM_ID)

       IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_DOUBLE,INDIM,KDIM_ID,IVAR_ID)
       IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
       
       ! 
       !Write optional attribute
       IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN  
            IATT=SIZE(HATT_TITLE)
            IF (IATT .EQ. SIZE(HATT_TEXT)) THEN
                    DO JATT=1,IATT
                      ILEN=LEN_TRIM(HATT_TEXT(JATT))
                      YPAS=HATT_TEXT(JATT)
                      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),ILEN,HATT_TEXT(JATT))
                    ENDDO
            ENDIF
       ENDIF
        ! end define mode
       IRET(3)=NF_ENDDEF(KFILE_ID) 

IF (LHOOK) CALL DR_HOOK('DEF_VAR_NETCDF',1,ZHOOK_HANDLE)
END SUBROUTINE DEF_VAR_NETCDF
