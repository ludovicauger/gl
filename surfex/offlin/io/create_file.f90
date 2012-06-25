!------------------------------------------------------------------------------------
!****************************************************************************
MODULE MODI_CREATE_FILE
INTERFACE
      SUBROUTINE CREATE_FILE(HFILE,KDIMS,HNAME_DIM,KFILE_ID,KDIM_ID)
!
CHARACTER(LEN=*),             INTENT(IN)          :: HFILE
INTEGER, DIMENSION(:),        INTENT(IN)          :: KDIMS
CHARACTER(LEN=*),DIMENSION(:),INTENT(IN)          :: HNAME_DIM
INTEGER,                      INTENT(INOUT)       :: KFILE_ID
INTEGER, DIMENSION(:),        INTENT(INOUT)       :: KDIM_ID
END SUBROUTINE CREATE_FILE
END INTERFACE

END MODULE MODI_CREATE_FILE
!****************************************************************************
!------------------------------------------------------------------------------------
      SUBROUTINE CREATE_FILE(HFILE,KDIMS,HNAME_DIM,KFILE_ID,KDIM_ID)
!
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
!
INCLUDE "netcdf.inc"
!
! dummy arguments
!
CHARACTER(LEN=*),             INTENT(IN)          :: HFILE
INTEGER, DIMENSION(:),        INTENT(IN)          :: KDIMS
CHARACTER(LEN=*),DIMENSION(:),INTENT(IN)          :: HNAME_DIM
INTEGER,                      INTENT(INOUT)       :: KFILE_ID
INTEGER, DIMENSION(:),        INTENT(INOUT)       :: KDIM_ID
!
!* local variables
!
INTEGER :: IRET,ILEN,JNBDIM,INBDIM
CHARACTER(LEN=50) :: YFILE
!----------------------------------------------------
!
! 1.0  create files
!-------------------
ILEN=LEN_TRIM(HFILE)
YFILE=HFILE(:LEN_TRIM(HFILE))
iret = NF_CREATE(YFILE, 0, KFILE_ID) 

IF (IRET.NE.NF_NOERR) CALL HANDLE_ERR(IRET,'CREATE_FILE')

! 2.0  define dimensions
!-----------------------
INBDIM=SIZE(KDIMS)
DO JNBDIM=1,INBDIM
   iret=NF_DEF_DIM(KFILE_ID,HNAME_DIM(JNBDIM),KDIMS(JNBDIM),KDIM_ID(JNBDIM))
ENDDO

END SUBROUTINE CREATE_FILE
!
!-------------------------------------------------------------------------------------------------
