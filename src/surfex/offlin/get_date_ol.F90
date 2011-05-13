!     #############################
      MODULE MODI_GET_DATE_OL
!     #############################
!
INTERFACE

      SUBROUTINE GET_DATE_OL(TPTIME,HDATE)

USE MODD_TYPE_DATE_SURF, ONLY: DATE_TIME

        TYPE(DATE_TIME), INTENT(IN)      :: TPTIME      ! current date and time
        CHARACTER(LEN=*), INTENT(OUT)    :: HDATE

      END SUBROUTINE GET_DATE_OL
END INTERFACE
!
END MODULE MODI_GET_DATE_OL
!
!     #######################################################
      SUBROUTINE GET_DATE_OL(TPTIME,HDATE)
!     #######################################################
!!****  *GET_DATE_OL* - gets the initial date of the simulation to write in
!                       netcdf file
!!
!!    PURPOSE
!!    -------
!!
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
!!	S. Faroux   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    06/2010 
!-------------------------------------------------------------------------------
!
USE MODD_TYPE_DATE_SURF, ONLY: DATE_TIME
!
USE MODN_IO_OFFLINE,       ONLY : XTSTEP_OUTPUT
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
!
TYPE(DATE_TIME), INTENT(IN)      :: TPTIME      ! current date and time
CHARACTER(LEN=*), INTENT(OUT)    :: HDATE
CHARACTER(LEN=10)                :: YPAS2
INTEGER, DIMENSION(3)            :: ITIME
INTEGER                          :: ISEC
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_GET_DATE_OL:GET_DATE_OL',0,ZHOOK_HANDLE)
!
ISEC=NINT(TPTIME%TIME-(XTSTEP_OUTPUT-FLOOR(XTSTEP_OUTPUT/86400)*86400))
ITIME(1)=FLOOR(ISEC/3600.)
ITIME(2)=FLOOR((ISEC-ITIME(1)*3600)/60.)
ITIME(3)=ISEC-ITIME(1)*3600-ITIME(2)*60 

HDATE='seconds since '

WRITE(YPAS2,'(i4)') TPTIME%TDATE%YEAR
HDATE=trim(HDATE)//' '//trim(YPAS2)//'-'
WRITE(YPAS2,'(i2)') TPTIME%TDATE%MONTH
HDATE=trim(HDATE)//trim(adjustl(YPAS2))//'-'
WRITE(YPAS2,'(i2)') TPTIME%TDATE%DAY
HDATE=trim(HDATE)//trim(adjustl(YPAS2))//' '

CALL WRITE_HOUR(ITIME(1),1,HDATE)
HDATE=trim(HDATE)//'-'
CALL WRITE_HOUR(ITIME(2),0,HDATE)
HDATE=trim(HDATE)//'-'
CALL WRITE_HOUR(ITIME(3),0,HDATE)

IF (LHOOK) CALL DR_HOOK('MODI_GET_DATE_OL:GET_DATE_OL',1,ZHOOK_HANDLE)

CONTAINS


SUBROUTINE WRITE_HOUR(IHOUR,ISPACE,HTDATE)
!
INTEGER, INTENT(IN)             :: IHOUR
INTEGER, INTENT(IN)             :: ISPACE
CHARACTER(LEN=*), INTENT(INOUT) :: HTDATE
CHARACTER(LEN=10)               :: YPAS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!      
IF (LHOOK) CALL DR_HOOK('MODI_GET_DATE_OL:WRITE_HOUR',0,ZHOOK_HANDLE)
!
IF (IHOUR.LT.10) THEN
  WRITE(YPAS,'(i1)') IHOUR
  IF (ISPACE==1) THEN
    HTDATE=trim(HTDATE)//' 0'//trim(YPAS)
  ELSE
    HTDATE=trim(HTDATE)//'0'//trim(YPAS)
  ENDIF
ELSE
  WRITE(YPAS,'(i2)') IHOUR
  IF (ISPACE==1) THEN
    HTDATE=trim(HTDATE)//' '//trim(YPAS)
  ELSE
    HTDATE=trim(HTDATE)//trim(YPAS)
  ENDIF
ENDIF
!
IF (LHOOK) CALL DR_HOOK('MODI_GET_DATE_OL:WRITE_HOUR',1,ZHOOK_HANDLE)
!
END SUBROUTINE WRITE_HOUR


END SUBROUTINE GET_DATE_OL
