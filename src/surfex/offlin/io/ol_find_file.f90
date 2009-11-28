!###############################
MODULE MODI_OL_FIND_FILE
!###############################
!
INTERFACE
!
   SUBROUTINE OL_FIND_FILE(HNAME,HFILE,HIN_OUT)

CHARACTER(LEN=*),   INTENT(IN) :: HNAME
CHARACTER(LEN=*),   INTENT(IN) :: HIN_OUT
CHARACTER(LEN=100), INTENT(OUT):: HFILE


!
END SUBROUTINE OL_FIND_FILE
END INTERFACE
END MODULE MODI_OL_FIND_FILE
!
!     ###############################
       SUBROUTINE OL_FIND_FILE(HNAME,HFILE,HIN_OUT)
!     ###############################
!
!!****  *OL_FIND_FILE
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
!!      F. Habets   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    07-03
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------

USE MODD_OL_FILEID


IMPLICIT NONE
INCLUDE "netcdf.inc"


! 
CHARACTER(LEN=*),   INTENT(IN) :: HNAME
CHARACTER(LEN=*),   INTENT(IN) :: HIN_OUT
CHARACTER(LEN=100), INTENT(OUT):: HFILE

CHARACTER(LEN=100)             :: HFILE_PAS,HNAME_PAS
INTEGER :: JRET,JRET_TEST
INTEGER :: IFILE,JFILE,IFILE_ID,IVAR_ID

!******************************************
HNAME_PAS=HNAME(:LEN_TRIM(HNAME))
IF (HIN_OUT(:LEN_TRIM(HIN_OUT)) == 'IN') THEN
        IFILE=SIZE(XNETCDF_FILENAME_IN)
ELSE
        IFILE=SIZE(XNETCDF_FILENAME_OUT)
ENDIF

JRET_TEST=NF_NOERR+1
JFILE=1

DO WHILE ((JFILE <= IFILE) .AND. (JRET_TEST /= NF_NOERR))
     IF (HIN_OUT(:LEN_TRIM(HIN_OUT)) == 'IN') THEN
          HFILE_PAS=XNETCDF_FILENAME_IN(JFILE)
       ELSE
          HFILE_PAS=XNETCDF_FILENAME_OUT(JFILE)
     ENDIF
     HFILE=HFILE_PAS(:LEN_TRIM(HFILE_PAS))
     JRET=NF_OPEN(HFILE,NF_NOWRITE,IFILE_ID)
     JRET_TEST=NF_INQ_VARID(IFILE_ID,HNAME_PAS,IVAR_ID)
     JFILE=JFILE+1
     JRET=NF_CLOSE(IFILE_ID)
ENDDO

IF (JRET_TEST == NF_NOERR) THEN 
!        print *,'Variable ',HNAME_PAS, &
!              ' found in file ',HFILE(:LEN_TRIM(HNAME))
  ELSE
!        print *,'Variable ',HNAME_PAS,' not found'
        HFILE='NONE'
ENDIF

END SUBROUTINE OL_FIND_FILE
