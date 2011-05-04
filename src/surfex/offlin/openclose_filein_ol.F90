!     ######
      MODULE MODI_OPENCLOSE_FILEIN_OL
!     #############################
!
INTERFACE
      SUBROUTINE OPEN_FILEIN_OL
      END SUBROUTINE OPEN_FILEIN_OL
END INTERFACE
!
INTERFACE
      SUBROUTINE CLOSE_FILEIN_OL
      END SUBROUTINE CLOSE_FILEIN_OL
END INTERFACE
!
END MODULE MODI_OPENCLOSE_FILEIN_OL

!------------------------------------------------------------

!     ######
      SUBROUTINE OPEN_FILEIN_OL
!     #######################################################
!!****  *OPEN_FILEIN_OL* - 

USE MODD_OL_FILEID, ONLY : XNETCDF_FILENAME_IN, XID_IN, &
                           XVAR_TO_FILEIN, XID_VARIN

IMPLICIT NONE
INCLUDE "netcdf.inc"

INTEGER, DIMENSION(:), ALLOCATABLE :: ITEMP
INTEGER :: JFILE,IFILE_ID
INTEGER :: JRET, INB

!******************************************

INB=0
ALLOCATE(ITEMP(SIZE(XNETCDF_FILENAME_IN)))

DO JFILE=1,SIZE(XNETCDF_FILENAME_IN)
  JRET=NF_OPEN(XNETCDF_FILENAME_IN(JFILE),NF_NOWRITE,IFILE_ID)
  IF (JRET.EQ.NF_NOERR) THEN
          INB=INB+1
          ITEMP(INB)=IFILE_ID
  ENDIF
ENDDO

ALLOCATE(XID_IN(INB))
XID_IN=ITEMP(1:INB)

ALLOCATE(XVAR_TO_FILEIN(0))
ALLOCATE(XID_VARIN(0))

!******************************************

END SUBROUTINE OPEN_FILEIN_OL

!--------------------------------------------
!     ######
      SUBROUTINE CLOSE_FILEIN_OL
!     #######################################################
!!****  *CLOSE_FILEIN_OL* - 
!
USE MODD_OL_FILEID, ONLY : XID_IN, XVAR_TO_FILEIN, XID_VARIN

IMPLICIT NONE
INCLUDE "netcdf.inc"

INTEGER :: JFILE, JRET

!**************************************************

DO JFILE=1,SIZE(XID_IN)
  JRET=NF_CLOSE(XID_IN(JFILE))
ENDDO

DEALLOCATE(XID_IN)
DEALLOCATE(XVAR_TO_FILEIN)
DEALLOCATE(XID_VARIN)

!******************************************

END SUBROUTINE CLOSE_FILEIN_OL
