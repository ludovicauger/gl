!****************************************************************************
MODULE MODI_HANDLE_ERR
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
INTERFACE 
        SUBROUTINE HANDLE_ERR(IRET,HNAME)

integer, intent(in)             :: iret
character(LEN=*),intent(in)     :: HNAME
END SUBROUTINE HANDLE_ERR
END INTERFACE

END MODULE MODI_HANDLE_ERR
!****************************************************************************

!****************************************************************************


!---------------------------------------------------------------------------------
!---------------------------------------------------------------------------------
        SUBROUTINE HANDLE_ERR(IRET,HNAME)
        USE PARKIND1, ONLY : JPRB
        USE YOMHOOK , ONLY : LHOOK, DR_HOOK

implicit none

INCLUDE "netcdf.inc"

integer,         intent(in)     :: iret
character(LEN=*),intent(in)     :: HNAME

! - - - - - - - - - - - - - - - - - - - - - - - - - - - 

        REAL(KIND=JPRB) :: ZHOOK_HANDLE
        IF (LHOOK) CALL DR_HOOK('HANDLE_ERR',0,ZHOOK_HANDLE)
        if (iret /= NF_NOERR) then
           write(*,*)'HANDLE_ERR: ',nf_strerror(iret)
           CALL ABOR1_SFX('HANFLE_ERR: ABORTING PROGRAM TO WRITE A NETCDF FILE: '//HNAME)
        endif

IF (LHOOK) CALL DR_HOOK('HANDLE_ERR',1,ZHOOK_HANDLE)
END SUBROUTINE HANDLE_ERR
!
