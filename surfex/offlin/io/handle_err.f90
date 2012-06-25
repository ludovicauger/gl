!****************************************************************************
MODULE MODI_HANDLE_ERR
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

implicit none

INCLUDE "netcdf.inc"

integer,         intent(in)     :: iret
character(LEN=*),intent(in)     :: HNAME

! - - - - - - - - - - - - - - - - - - - - - - - - - - - 

        if (iret /= NF_NOERR) then
           write(*,*)'HANDLE_ERR: ',nf_strerror(iret)
           CALL ABOR1_SFX('HANFLE_ERR: ABORTING PROGRAM TO WRITE A NETCDF FILE: '//HNAME)
        endif

END SUBROUTINE HANDLE_ERR
!
