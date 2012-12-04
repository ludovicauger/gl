!****************************************************************************
MODULE MODI_WRITE_NETCDF

#if defined(ALADIN) && defined(USE_NETCDF)
!
!****************************************************************************
! Purpose: set of sebroutine to read and write subroutine.
!-------------------------------------------------------------------------------------------------
!****************************************************************************
!
INTERFACE WRITE_NETCDF
!
SUBROUTINE WRITE_NETCDF_CHARACTER_0D (KFILE_ID,HNAME,HLONG_NAME,HVAL,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
CHARACTER(LEN=*),                       INTENT(IN) :: HVAL
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT

END SUBROUTINE WRITE_NETCDF_CHARACTER_0D

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_CHARACTER_1D (KFILE_ID,HNAME,HLONG_NAME,HVAL,KDIM_ID1,KDIM_ID2,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1,KDIM_ID2
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
CHARACTER(LEN=*),DIMENSION(:),          INTENT(IN) :: HVAL
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT

END SUBROUTINE WRITE_NETCDF_CHARACTER_1D

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_INTEGER_0D(KFILE_ID,HNAME,HLONG_NAME,KTAB_0D,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),INTENT(IN)                      :: KFILE_ID
CHARACTER(LEN=*),  INTENT(IN)                      :: HNAME
CHARACTER(LEN=*),  INTENT(IN)                      :: HLONG_NAME
INTEGER(KIND=JPIM),INTENT(IN)                      :: KTAB_0D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
END SUBROUTINE WRITE_NETCDF_INTEGER_0D

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_INTEGER_1D(KFILE_ID,HNAME,HLONG_NAME,KTAB_1D,KDIM_ID1,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1
INTEGER(KIND=JPIM),DIMENSION(:),        INTENT(IN) :: KTAB_1D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
END SUBROUTINE WRITE_NETCDF_INTEGER_1D

!---------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_INTEGER_2D(KFILE_ID,HNAME,HLONG_NAME,KTAB_2D,KDIM_ID1,KDIM_ID2,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1,KDIM_ID2
INTEGER(KIND=JPIM),DIMENSION(:,:),      INTENT(IN) :: KTAB_2D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
END SUBROUTINE WRITE_NETCDF_INTEGER_2D

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_0D(KFILE_ID,HNAME,HLONG_NAME,PVAL,HATT_TITLE,HATT_TEXT) 
! 
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
REAL(KIND=JPRB),                        INTENT(IN) :: PVAL   
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
END SUBROUTINE WRITE_NETCDF_DOUBLE_0D

!---------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_1D(KFILE_ID,HNAME,HLONG_NAME,PTAB_1D,KDIM_ID1,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1
REAL(KIND=JPRB),DIMENSION(:),           INTENT(IN) :: PTAB_1D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
END SUBROUTINE WRITE_NETCDF_DOUBLE_1D

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_2D(KFILE_ID,HNAME,HLONG_NAME,PTAB_2D,KDIM_ID1,KDIM_ID2,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1,KDIM_ID2
REAL(KIND=JPRB),DIMENSION(:,:),         INTENT(IN) :: PTAB_2D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
END SUBROUTINE WRITE_NETCDF_DOUBLE_2D

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_3D(KFILE_ID,HNAME,HLONG_NAME,PTAB_3D,KDIM_ID1,KDIM_ID2,KDIM_ID3,HATT_TITLE,HATT_TEXT)
!
USE GLKIND, ONLY                                    : JPRB,JPIM
INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM)             ,        INTENT(IN) :: KDIM_ID1,KDIM_ID2,KDIM_ID3
REAL(KIND=JPRB),DIMENSION(:,:,:),       INTENT(IN) :: PTAB_3D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
END SUBROUTINE WRITE_NETCDF_DOUBLE_3D

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_1D_PART(KFILE_ID,HNAME,PTAB_1D,KSTART,KCOUNT,KSTRIDE)
!
USE GLKIND, ONLY                            : JPRB,JPIM
INTEGER(KIND=JPIM),             INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),               INTENT(IN) :: HNAME
REAL(KIND=JPRB),DIMENSION(:),   INTENT(IN) :: PTAB_1D
INTEGER(KIND=JPIM),DIMENSION(:),INTENT(IN) :: KSTART,KCOUNT,KSTRIDE
END SUBROUTINE WRITE_NETCDF_DOUBLE_1D_PART

!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_2D_PART(KFILE_ID,HNAME,PTAB_2D,KSTART,KCOUNT,KSTRIDE)
!
USE GLKIND, ONLY                            : JPRB,JPIM
INTEGER(KIND=JPIM),             INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),               INTENT(IN) :: HNAME
REAL(KIND=JPRB),DIMENSION(:,:), INTENT(IN) :: PTAB_2D
INTEGER(KIND=JPIM),DIMENSION(:),INTENT(IN) :: KSTART,KCOUNT,KSTRIDE
END SUBROUTINE WRITE_NETCDF_DOUBLE_2D_PART
!-------------------------------------------------------------------------------------------------
END INTERFACE !WRITE_NETCDF

#endif
END MODULE MODI_WRITE_NETCDF

#if defined(ALADIN) && defined(USE_NETCDF)

!****************************************************************************
!
!-------------------------------------------------------------------------------------------------
!   WRITE_NETCDF_CHARACTER_0D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_CHARACTER_0D(KFILE_ID,HNAME,HLONG_NAME,HVAL,HATT_TITLE,HATT_TEXT)
USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
CHARACTER(LEN=*),                       INTENT(IN) :: HVAL   
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT

! ** local variables
!
INTEGER(KIND=JPIM)              :: KDIM_ID1
INTEGER(KIND=JPIM)              :: JRET,IVAR_ID,ILEN,JATT
INTEGER(KIND=JPIM),DIMENSION(4) :: IRET=NF_NOERR
INTEGER(KIND=JPIM),DIMENSION(1) :: ISTART,ICOUNT
CHARACTER(LEN=100)              :: YPAS

write(*,*) 'WRITE_NETCDF_CHARACTER_0D '//HNAME

!--------------------------------------
!define mode
JRET=NF_REDEF(KFILE_ID) 

!define variabales
IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_CHAR,1,KDIM_ID1,IVAR_ID)
IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
! 
!Write optional attribute
IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
  DO JATT=1,SIZE(HATT_TITLE)
    JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
  ENDDO
ENDIF
!end define mode
IRET(3)=NF_ENDDEF(KFILE_ID) 

!write variables
ILEN=LEN_TRIM(HVAL)
ISTART(1)=1
ICOUNT(1)=ILEN
YPAS=HVAL(:LEN_TRIM(HVAL))
IRET(4) = NF_PUT_VAR_TEXT (KFILE_ID,IVAR_ID,YPAS)

!test error
DO JRET=1,4
  IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_CHARACTER')
ENDDO
END SUBROUTINE WRITE_NETCDF_CHARACTER_0D

!-------------------------------------------------------------------------------------------------
!  WRITE_NETCDF_CHARACTER_1D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_CHARACTER_1D (KFILE_ID,HNAME,HLONG_NAME,HVAL,KDIM_ID1,KDIM_ID2,HATT_TITLE,HATT_TEXT)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1,KDIM_ID2
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
CHARACTER(LEN=*),DIMENSION(:),          INTENT(IN) :: HVAL   
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM)                :: JRET,IVAR_ID,JSIZE,JATT
INTEGER(KIND=JPIM), DIMENSION(20) :: IRET=NF_NOERR
INTEGER(KIND=JPIM), DIMENSION(2)  :: IDIMS_ID,ICOUNT,ISTART
!--------------------------------------

write(*,*) 'WRITE_NETCDF_CHARACTER_1D '//HNAME

!define mode
JRET=NF_REDEF(KFILE_ID) 
!define variable
IDIMS_ID(1)=KDIM_ID1
IDIMS_ID(2)=KDIM_ID2
IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_CHAR,2,IDIMS_ID,IVAR_ID)
IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
! 
!Write optional attribute
IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
  DO JATT=1,SIZE(HATT_TITLE)
    JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
  ENDDO
ENDIF

!end define mode
IRET(3)=NF_ENDDEF(KFILE_ID) 
!write variables
ISTART(1)=1 
ICOUNT(1)=19
DO JSIZE=1,SIZE(HVAL) 
  ISTART(2)=JSIZE
  ICOUNT(2)=1
  IRET(4) = NF_PUT_VARA_TEXT (KFILE_ID,IVAR_ID,ISTART,ICOUNT,HVAL(JSIZE),20)
ENDDO

!test error
DO JRET=1,3+SIZE(HVAL) 
  IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_CHARACTER_1D')
ENDDO
END SUBROUTINE WRITE_NETCDF_CHARACTER_1D

!-------------------------------------------------------------------------------------------------
!              WRITE_NETCDF_INTEGER_0D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_INTEGER_0D(KFILE_ID,HNAME,HLONG_NAME,KTAB_0D,HATT_TITLE,HATT_TEXT)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KTAB_0D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM)               :: KDIM_ID1,JATT
INTEGER(KIND=JPIM)               :: JRET,IVAR_ID
INTEGER(KIND=JPIM), DIMENSION(4) :: IRET=NF_NOERR
REAL(KIND=JPRB)                  :: ZAVG
!--------------------------------------

write(*,*) 'WRITE_NETCDF_INTEGER_0D '//HNAME

! Write array only if defined
IF (KTAB_0D /= XUNDEF) THEN
  ! test if the variable is already defined
  JRET=NF_INQ_VARID(KFILE_ID,HNAME,IVAR_ID)
  !define mode
  JRET=NF_REDEF(KFILE_ID)

  !define variable
  IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_INT,0,KDIM_ID1,IVAR_ID)
  IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
  ! 
  !Write optional attribute
  IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
    DO JATT=1,SIZE(HATT_TITLE)
      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
    ENDDO
  ENDIF
  ! End define mode
  IRET(3)=NF_ENDDEF(KFILE_ID) 

  !Write variable
  IRET(4)= NF_PUT_VAR_INT (KFILE_ID,IVAR_ID,KTAB_0D)
  !test error
  DO JRET=1,4
    IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_INTEGER_1D')
  ENDDO
ENDIF

END SUBROUTINE WRITE_NETCDF_INTEGER_0D

!-------------------------------------------------------------------------------------------------
!  WRITE_NETCDF_INTEGER_1D        
!-------------------------------------------------------------------------------------------------
!
SUBROUTINE WRITE_NETCDF_INTEGER_1D(KFILE_ID,HNAME,HLONG_NAME,KTAB_1D,KDIM_ID1,HATT_TITLE,HATT_TEXT)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1
INTEGER(KIND=JPIM),DIMENSION(:),        INTENT(IN) :: KTAB_1D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM)               :: JRET,IVAR_ID,JATT
INTEGER(KIND=JPIM), DIMENSION(4) :: IRET=NF_NOERR
REAL(KIND=JPRB)                  :: ZAVG

write(*,*) 'WRITE_NETCDF_INTEGER_1D '//HNAME

ZAVG=SUM(KTAB_1D)/SIZE(KTAB_1D)

! Write array only if defined
IF (ZAVG /= XUNDEF) THEN
  !define mode
  JRET=NF_REDEF(KFILE_ID)

  !define variable
  IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_INT,1,KDIM_ID1,IVAR_ID)
  IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
  ! 
  !Write optional attribute
  IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
    DO JATT=1,SIZE(HATT_TITLE)
      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
    ENDDO
  ENDIF
  ! End define mode
  IRET(3)=NF_ENDDEF(KFILE_ID) 
  !Write variable
  IRET(4)= NF_PUT_VAR_INT (KFILE_ID,IVAR_ID,KTAB_1D)
  !test error
  DO JRET=1,4
    IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_INTEGER_1D')
  ENDDO
ENDIF
END SUBROUTINE WRITE_NETCDF_INTEGER_1D
!
!------------------------------------------------------------------------------------
!  WRITE_NETCDF_INTEGER_2D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_INTEGER_2D(KFILE_ID,HNAME,HLONG_NAME,KTAB_2D,KDIM_ID1,KDIM_ID2,HATT_TITLE,HATT_TEXT)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1,KDIM_ID2
INTEGER(KIND=JPIM),DIMENSION(:,:),      INTENT(IN) :: KTAB_2D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM)               :: JRET,IVAR_ID,JATT
INTEGER(KIND=JPIM), DIMENSION(2) :: IDIMS_ID
INTEGER(KIND=JPIM), DIMENSION(4) :: IRET=NF_NOERR
REAL(KIND=JPRB)                  :: ZAVG
!--------------------------------------

write(*,*) 'WRITE_NETCDF_INTEGER_2D '//HNAME

ZAVG=SUM(KTAB_2D)/SIZE(KTAB_2D)

! Write array only if defined
IF (ZAVG /= XUNDEF) THEN
  !define mode
  JRET=NF_REDEF(KFILE_ID)

  !define variable
  IDIMS_ID(1)=KDIM_ID1
  IDIMS_ID(2)=KDIM_ID2
  IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_INT,2,IDIMS_ID,IVAR_ID)
  IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
  ! 
  !Write optional attribute
  IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
    DO JATT=1,SIZE(HATT_TITLE)
      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
    ENDDO
  ENDIF
  ! End define mode
  IRET(3)=NF_ENDDEF(KFILE_ID) 

  !Write variable
  IRET(4)= NF_PUT_VAR_INT (KFILE_ID,IVAR_ID,KTAB_2D)

  !test error
  DO JRET=1,4
    IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_INTEGER_2D')
  ENDDO
ENDIF
END SUBROUTINE WRITE_NETCDF_INTEGER_2D

!-------------------------------------------------------------------------------------------------
!   WRITE_NETCDF_DOUBLE_0D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_0D(KFILE_ID,HNAME,HLONG_NAME,PVAL,HATT_TITLE,HATT_TEXT)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
REAL(KIND=JPRB),                        INTENT(IN) :: PVAL   
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM)              :: JRET,IVAR_ID,IDIM_ID,JATT
INTEGER(KIND=JPIM),DIMENSION(4) :: IRET=NF_NOERR
!--------------------------------------

write(*,*) 'WRITE_NETCDF_DOUBLE_0D '//HNAME

! Write array only if defined
IF (PVAL /= XUNDEF) THEN
  !Put netcdf file in define mode
  JRET=NF_REDEF(KFILE_ID) 
  ! define variables
  IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_DOUBLE,0,IDIM_ID,IVAR_ID)
  IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
  ! 
  !Write optional attribute
  IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
    DO JATT=1,SIZE(HATT_TITLE)
      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
    ENDDO
  ENDIF
  !
  ! End define mode
  IRET(3)=NF_ENDDEF(KFILE_ID) 
  ! Write variables
  IRET(4)= NF_PUT_VAR_DOUBLE (KFILE_ID,IVAR_ID,PVAL)
  !
  ! test error
  DO JRET=1,4 
    IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_NETCDF_0D')
  ENDDO
ENDIF
END SUBROUTINE WRITE_NETCDF_DOUBLE_0D

!-------------------------------------------------------------------------------------------------
!    WRITE_NETCDF_DOUBLE_1D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_1D(KFILE_ID,HNAME,HLONG_NAME,PTAB_1D,KDIM_ID1,HATT_TITLE,HATT_TEXT)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1
REAL(KIND=JPRB),DIMENSION(:),           INTENT(IN) :: PTAB_1D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM), DIMENSION(4) :: IRET=NF_NOERR
INTEGER(KIND=JPIM)               :: JRET,IVAR_ID,JATT
REAL(KIND=JPRB)                  :: ZAVG
!--------------------------------------

write(*,*) 'WRITE_NETCDF_DOUBLE_1D '//HNAME

ZAVG=SUM(PTAB_1D)/SIZE(PTAB_1D)
! Write array only if defined
IF (ZAVG /= XUNDEF) THEN
  !define mode
  JRET=NF_REDEF(KFILE_ID) 
  ! define variable
  IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_DOUBLE,1,KDIM_ID1,IVAR_ID)
  IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
  ! 
  !Write optional attribute
  IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
    DO JATT=1,SIZE(HATT_TITLE)
      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
    ENDDO
  ENDIF
  !end define mode
  IRET(3)=NF_ENDDEF(KFILE_ID) 
  !write variables
  IRET(4) = NF_PUT_VAR_DOUBLE(KFILE_ID,IVAR_ID,PTAB_1D(:))
  !test error
  DO JRET=1,4
    IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_NETCDF_1D') 
  ENDDO
ENDIF
END SUBROUTINE WRITE_NETCDF_DOUBLE_1D

!-------------------------------------------------------------------------------------------------
!  WRITE_NETCDF_DOUBLE_2D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_2D(KFILE_ID,HNAME,HLONG_NAME,PTAB_2D,KDIM_ID1,KDIM_ID2,HATT_TITLE,HATT_TEXT)
USE GLKIND, ONLY : JPRB,JPIM

USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1,KDIM_ID2
REAL(KIND=JPRB),DIMENSION(:,:),         INTENT(IN) :: PTAB_2D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM)               :: JRET,IVAR_ID,JATT
INTEGER(KIND=JPIM), DIMENSION(4) :: IRET=NF_NOERR
INTEGER(KIND=JPIM), DIMENSION(2) :: IDIMS_ID
REAL(KIND=JPRB)                  :: ZAVG
!--------------------------------------

write(*,*) 'WRITE_NETCDF_DOUBLE_2D '//HNAME

ZAVG=SUM(PTAB_2D)/SIZE(PTAB_2D)

! Write array only if defined
IF (ZAVG /= XUNDEF) THEN
  ! define mode
  JRET=NF_REDEF(KFILE_ID) 
  !define variables in the netcdf file
  IDIMS_ID(1)=KDIM_ID1
  IDIMS_ID(2)=KDIM_ID2

  IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_DOUBLE,2,IDIMS_ID,IVAR_ID)
  IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
  ! 
  !Write optional attribute
  IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN  
    DO JATT=1,SIZE(HATT_TITLE)
      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
    ENDDO
  ENDIF
  ! end define mode
  IRET(3)=NF_ENDDEF(KFILE_ID) 
  !Write variables
  IRET(4) = NF_PUT_VAR_DOUBLE(KFILE_ID,IVAR_ID,PTAB_2D)

  ! test error
  DO JRET=1,4 
    IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_NETCDF_2D')
  ENDDO
ENDIF
END SUBROUTINE WRITE_NETCDF_DOUBLE_2D

!-------------------------------------------------------------------------------------------------
! WRITE_NETCDF_DOUBLE_3D
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_3D(KFILE_ID,HNAME,HLONG_NAME,PTAB_3D,KDIM_ID1,KDIM_ID2,KDIM_ID3,HATT_TITLE,HATT_TEXT)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"

INTEGER(KIND=JPIM),                     INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),                       INTENT(IN) :: HNAME
CHARACTER(LEN=*),                       INTENT(IN) :: HLONG_NAME
INTEGER(KIND=JPIM),                     INTENT(IN) :: KDIM_ID1,KDIM_ID2,KDIM_ID3
REAL(KIND=JPRB),DIMENSION(:,:,:),       INTENT(IN) :: PTAB_3D
CHARACTER(LEN=*),DIMENSION(:),OPTIONAL, INTENT(IN) :: HATT_TITLE,HATT_TEXT
!
! ** local variables
!
INTEGER(KIND=JPIM)               :: JRET,IVAR_ID,JATT
INTEGER(KIND=JPIM), DIMENSION(4) :: IRET=NF_NOERR
INTEGER(KIND=JPIM), DIMENSION(3) :: IDIMS_ID
REAL(KIND=JPRB)                  :: ZAVG
!--------------------------------------

write(*,*) 'WRITE_NETCDF_DOUBLE_3D '//HNAME

ZAVG=SUM(PTAB_3D)/SIZE(PTAB_3D)

! Write array only if defined
IF (ZAVG /= XUNDEF) THEN
  ! define mode
  JRET=NF_REDEF(KFILE_ID) 
  !define variables in the netcdf file
  IDIMS_ID(1)=KDIM_ID1
  IDIMS_ID(2)=KDIM_ID2
  IDIMS_ID(3)=KDIM_ID3

  IRET(1) = NF_DEF_VAR      (KFILE_ID,HNAME,NF_DOUBLE,3,IDIMS_ID,IVAR_ID)
  IRET(2) = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,'long_name',LEN_TRIM(HLONG_NAME),HLONG_NAME)
  ! 
  !Write optional attribute
  IF (PRESENT(HATT_TITLE).AND.PRESENT(HATT_TEXT)) THEN
    DO JATT=1,SIZE(HATT_TITLE)
      JRET = NF_PUT_ATT_TEXT (KFILE_ID,IVAR_ID,HATT_TITLE(JATT),LEN_TRIM(HATT_TEXT(JATT)),HATT_TEXT(JATT))
    ENDDO
  ENDIF
  ! end define mode
  IRET(3)=NF_ENDDEF(KFILE_ID) 
  !Write variables
  IRET(4) = NF_PUT_VAR_DOUBLE(KFILE_ID,IVAR_ID,PTAB_3D)

  ! test error
  DO JRET=1,4 
    IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_NETCDF_3D')
  ENDDO
ENDIF
END SUBROUTINE WRITE_NETCDF_DOUBLE_3D

!-------------------------------------------------------------------------------------------------
!  WRITE_NETCDF_DOUBLE_1D_PART
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_1D_PART(KFILE_ID,HNAME,PTAB_1D,KSTART,KCOUNT,KSTRIDE)

USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"
!
! global variables
INTEGER(KIND=JPIM),             INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),               INTENT(IN) :: HNAME
REAL(KIND=JPRB),DIMENSION(:),   INTENT(IN) :: PTAB_1D
INTEGER(KIND=JPIM),DIMENSION(:),INTENT(IN) :: KSTART,KCOUNT,KSTRIDE
!
! local variables
INTEGER(KIND=JPIM)               :: IVAR_ID,JRET
INTEGER(KIND=JPIM), DIMENSION(2) :: IRET=NF_NOERR
!--------------------------------------

write(*,*) 'WRITE_NETCDF_DOUBLE_1D_PART '//HNAME

!find var_id
IRET(1)=NF_INQ_VARID(KFILE_ID,HNAME,IVAR_ID)
!write_variable
IRET(2) = NF_PUT_VARS_DOUBLE (KFILE_ID,IVAR_ID,KSTART,KCOUNT,KSTRIDE,PTAB_1D)

!check for error
DO JRET=1,2 
  IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_NETCDF_DOUBLE_1D_PART')
ENDDO
END SUBROUTINE WRITE_NETCDF_DOUBLE_1D_PART

!-------------------------------------------------------------------------------------------------
! WRITE_NETCDF_DOUBLE_2D_PART 
!-------------------------------------------------------------------------------------------------
SUBROUTINE WRITE_NETCDF_DOUBLE_2D_PART(KFILE_ID,HNAME,PTAB_2D,KSTART,KCOUNT,KSTRIDE)
!
USE GLKIND, ONLY : JPRB,JPIM
USE MODD_SURF_PAR
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
#include "netcdf.inc"
!
! global variables
INTEGER(KIND=JPIM),             INTENT(IN) :: KFILE_ID
CHARACTER(LEN=*),               INTENT(IN) :: HNAME
REAL(KIND=JPRB),DIMENSION(:,:), INTENT(IN) :: PTAB_2D
INTEGER(KIND=JPIM),DIMENSION(:),INTENT(IN) :: KSTART,KCOUNT,KSTRIDE
!
! local variables
INTEGER(KIND=JPIM)               :: IVAR_ID,JRET
INTEGER(KIND=JPIM), DIMENSION(2) :: IRET=NF_NOERR
!--------------------------------------

write(*,*) 'WRITE_NETCDF_DOUBLE_2D_PART '//HNAME

!find var_id
IRET(1)=NF_INQ_VARID(KFILE_ID,HNAME,IVAR_ID)
!write_variable
IRET(2) = NF_PUT_VARS_DOUBLE (KFILE_ID,IVAR_ID,KSTART,KCOUNT,KSTRIDE,PTAB_2D)

!check for error
DO JRET=1,2 
  IF (IRET(JRET).NE.NF_NOERR) CALL HANDLE_ERR(IRET(JRET),'WRITE_NETCDF_DOUBLE_2D_PART')
ENDDO
END SUBROUTINE WRITE_NETCDF_DOUBLE_2D_PART

#endif
