!     #############################################################
      SUBROUTINE WRITE_SURFX0_OL(HREC,PFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEX0* - routine to read a real scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEX0 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
REAL,               INTENT(IN)  :: PFIELD   ! the real scalar to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT
!
!*      0.2   Declarations of local variables
!
INTEGER :: IVAR_ID,IFILE_ID,JRET,IVAL,ITYPE,INDIMS
INTEGER,DIMENSION(4) :: IRET
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
!----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_SURFX0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE_WRITE(HREC,IFILE_ID)
 
  IF (IFILE_ID /= 0) THEN
        
    ! 1. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 2. Put variable
    !----------------------------
    IRET(2)=NF_PUT_VAR_DOUBLE (IFILE_ID,IVAR_ID,PFIELD)

ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX0_OL',1,ZHOOK_HANDLE)

     

!  IF (KRESP /=0) THEN
!     CALL GET_LUOUT('OFFLIN',ILUOUT)
!     WRITE(ILUOUT,*) ' '
!     WRITE(ILUOUT,*) 'WARNING'
!     WRITE(ILUOUT,*) '-------'
!     WRITE(ILUOUT,*) ' '
!     WRITE(ILUOUT,*) 'error when writing article ', HREC,'KRESP=',KRESP
!     WRITE(ILUOUT,*) ' '
!  ENDIF

!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFX1_OL(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEX1* - routine to fill a real 1D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_SURFX1 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!    
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODI_UNPACK_SAME_RANK
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XSTRIDE,LPARTW,XSTARTW,XCOUNTW
USE MODI_HANDLE_ERR
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"


!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN) :: KL       ! number of points
REAL, DIMENSION(KL), INTENT(IN) :: PFIELD   ! array containing the data field
INTEGER,             INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN) :: HCOMMENT
CHARACTER(LEN=1),    INTENT(IN) :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(:),ALLOCATABLE :: ZTAB_1D ! array containing the data field

CHARACTER(LEN=100):: YFILE,YOUT          ! Filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(2) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(:),ALLOCATABLE :: ISTART,ICOUNT,ISTRIDE
INTEGER,DIMENSION(2) :: IRET
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!

IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_OL',0,ZHOOK_HANDLE)
KRESP=0
! 0. find filename
! -----------------

CALL OL_FIND_FILE_WRITE(HREC,IFILE_ID)

IF (IFILE_ID /= 0) THEN

    ! 1. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    IRET(1)=NF_INQ_VARDIMID(IFILE_ID,IVAR_ID,IDIMIDS)
    DO JDIM=1,INDIMS
         JRET=NF_INQ_DIMLEN(IFILE_ID,IDIMIDS(JDIM),IDIMLEN(JDIM))
    ENDDO
    ALLOCATE(ZTAB_1D(IDIMLEN(1)))
    IF (LMASK) THEN
        CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZTAB_1D)
      ELSE 
        ZTAB_1D(:)=PFIELD(:)
    ENDIF

    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 2. Put variable
    !----------------------------
    IF  (LPARTW) THEN
       ! write partially a time-matrix. 
            ! Have to find which of the dimension is the time dimension
            ALLOCATE(ISTART(INDIMS))
            ALLOCATE(ICOUNT(INDIMS))
            ALLOCATE(ISTRIDE(INDIMS))
            DO  JDIM=1,INDIMS
                 IRET=NF_INQ_DIMNAME(IFILE_ID,IDIMIDS(JDIM),YOUT)
                 IF ((INDEX(YOUT,'time') > 0).OR.(INDEX(YOUT,'TIME') >0) &
                     .OR.(INDEX(YOUT,'Time')>0.)) THEN 
                        ISTART(JDIM)=XSTARTW
                        ICOUNT(JDIM)=XCOUNTW
                        ISTRIDE(JDIM)=XSTRIDE
                   ELSE
                        ISTART(JDIM)=1
                        ICOUNT(JDIM)=IDIMLEN(JDIM)
                        ISTRIDE(JDIM)=1
                ENDIF
            ENDDO
            IRET(1)=NF_PUT_VARS_DOUBLE(IFILE_ID,IVAR_ID,ISTART,ICOUNT,ISTRIDE,ZTAB_1D)
            DEALLOCATE(ISTART)
            DEALLOCATE(ICOUNT)
            DEALLOCATE(ISTRIDE)
     ELSE
          IRET(1)=NF_PUT_VAR_DOUBLE(IFILE_ID,IVAR_ID,ZTAB_1D)
    ENDIF

    DEALLOCATE(ZTAB_1D)
    CALL HANDLE_ERR(IRET(1),'WX1')
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_OL',1,ZHOOK_HANDLE)
!
!

! IF (KRESP /=0) THEN
!    CALL GET_LUOUT('OFFLIN',ILUOUT)
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'WARNING'
!    WRITE(ILUOUT,*) '-------'
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'error when writing article ', HREC,'KRESP=',KRESP
!    WRITE(ILUOUT,*) ' '
! END IF
!  


!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX1_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFX1_TIME_OL(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEX1* - routine to fill a real 1D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_SURFX1 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!    
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODI_UNPACK_SAME_RANK
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XSTRIDE,LPARTW,XSTARTW,XCOUNTW,&
                           XTYPE,LTIME_WRITTEN
USE MODD_OL_FILEID,  ONLY: XID_SURF, XID_NATURE, XID_SEA, XID_WATER, XID_TOWN 
USE MODI_HANDLE_ERR
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"


!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN) :: KL       ! number of points
REAL, DIMENSION(KL), INTENT(IN) :: PFIELD   ! array containing the data field

INTEGER,             INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN) :: HCOMMENT
CHARACTER(LEN=1),    INTENT(IN) :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
INTEGER,DIMENSION(:), ALLOCATABLE :: NVAR     ! array of files ids
INTEGER                           :: JJ       !loop index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_TIME_OL',0,ZHOOK_HANDLE)
!
KRESP=0
!
IF (XTYPE==1) THEN
  ALLOCATE(NVAR(SIZE(XID_SURF)))
  NVAR=XID_SURF
ELSEIF (XTYPE==2) THEN
  ALLOCATE(NVAR(SIZE(XID_NATURE)))
  NVAR=XID_NATURE
ELSEIF (XTYPE==3) THEN
  ALLOCATE(NVAR(SIZE(XID_SEA)))
  NVAR=XID_SEA
ELSEIF (XTYPE==4) THEN
  ALLOCATE(NVAR(SIZE(XID_WATER)))
  NVAR=XID_WATER
ELSEIF (XTYPE==5) THEN
  ALLOCATE(NVAR(SIZE(XID_TOWN)))
  NVAR=XID_TOWN
ENDIF
!
IF (NVAR(1).NE.0) CALL WRITE_TIME(HREC,PFIELD,NVAR(1),KRESP)
DO JJ=2,SIZE(NVAR)
  IF (NVAR(JJ).NE.NVAR(JJ-1) .AND. NVAR(JJ).NE.0) CALL WRITE_TIME(HREC,PFIELD,NVAR(JJ),KRESP)
ENDDO
!
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_TIME_OL',1,ZHOOK_HANDLE)
!
CONTAINS
!
!-------------------------------------------------------------------------------
!
SUBROUTINE WRITE_TIME(HNAME,ZFIELD,IFILEID,KRSP)
!
!
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XSTRIDE,LPARTW,XSTARTW,XCOUNTW
USE MODI_HANDLE_ERR
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN) :: HNAME    ! name of the article to be read
INTEGER,             INTENT(IN) :: IFILEID  ! id of file to write in
REAL, DIMENSION(:),  INTENT(IN) :: ZFIELD   ! array containing the data field
INTEGER,             INTENT(OUT):: KRSP     ! KRSP  : return-code if a problem appears
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=100):: YFILE,YOUT          ! Filename

INTEGER :: IVAR_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(2) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(:),ALLOCATABLE :: ISTART,ICOUNT,ISTRIDE
INTEGER,DIMENSION(2) :: IRET
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!----------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_TIME_OL:WRITE_TIME',0,ZHOOK_HANDLE)
!
! 1. Find id of the variable
!----------------------------
IRET(1)=NF_INQ_VARID   (IFILEID,HREC,IVAR_ID)
IF (IRET(1).EQ.NF_NOERR) THEN
  IRET(1)=NF_INQ_VARNDIMS(IFILEID,IVAR_ID,INDIMS)
  IRET(1)=NF_INQ_VARDIMID(IFILEID,IVAR_ID,IDIMIDS)
  DO JDIM=1,INDIMS
    JRET=NF_INQ_DIMLEN(IFILEID,IDIMIDS(JDIM),IDIMLEN(JDIM))
  ENDDO

  IRET(1)=NF_INQ_VARID   (IFILEID,HREC,IVAR_ID)
    
  ! 2. Put variable
  !----------------------------
  IF  (LPARTW) THEN
    ! write partially a time-matrix. 
    ! Have to find which of the dimension is the time dimension
    ALLOCATE(ISTART(INDIMS))
    ALLOCATE(ICOUNT(INDIMS))
    ALLOCATE(ISTRIDE(INDIMS))
    DO  JDIM=1,INDIMS
      IRET=NF_INQ_DIMNAME(IFILEID,IDIMIDS(JDIM),YOUT)
      IF ((INDEX(YOUT,'time') > 0).OR.(INDEX(YOUT,'TIME') >0) &
                  .OR.(INDEX(YOUT,'Time')>0.)) THEN 
        ISTART(JDIM)=XSTARTW
        ICOUNT(JDIM)=XCOUNTW
        ISTRIDE(JDIM)=XSTRIDE
      ELSE
        ISTART(JDIM)=1
        ICOUNT(JDIM)=IDIMLEN(JDIM)
        ISTRIDE(JDIM)=1
      ENDIF
    ENDDO
    IRET(1)=NF_PUT_VARS_DOUBLE(IFILEID,IVAR_ID,ISTART,ICOUNT,ISTRIDE,ZFIELD)
    DEALLOCATE(ISTART)
    DEALLOCATE(ICOUNT)
    DEALLOCATE(ISTRIDE)
  ELSE
    IRET(1)=NF_PUT_VAR_DOUBLE(IFILEID,IVAR_ID,ZFIELD)
  ENDIF

  CALL HANDLE_ERR(IRET(1),'WX1TIME')
ENDIF
!
! 5. Check for errors
!--------------------
DO JRET=1,2
  IF (IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
!
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_TIME_OL:WRITE_TIME',1,ZHOOK_HANDLE)
!
END SUBROUTINE WRITE_TIME
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX1_TIME_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFX2_OL(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEX2* - routine to fill a real 2D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_SURFX2 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XSTRIDE,LPARTW,XSTARTW,XCOUNTW
USE MODI_UNPACK_SAME_RANK
USE MODI_HANDLE_ERR
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"
!
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN) :: KL1      ! number of points
INTEGER,                  INTENT(IN) :: KL2      ! 2nd dimension
REAL, DIMENSION(KL1,KL2), INTENT(IN) :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(IN) :: HCOMMENT
CHARACTER(LEN=1),    INTENT(IN) :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZTAB_2D  ! work array read in the file
REAL, DIMENSION(:,:), ALLOCATABLE :: ZAUX     ! work array read in the file
INTEGER, DIMENSION(:), ALLOCATABLE :: ISTART,ISTRIDE,ICOUNT

CHARACTER(LEN=100):: YOUT          ! filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(3) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
!-------------------------------------------------------------------------------
!

IF (LHOOK) CALL DR_HOOK('WRITE_SURFX2_OL',0,ZHOOK_HANDLE)
KRESP=0
! 0. find filename
! -----------------
CALL OL_FIND_FILE_WRITE(HREC,IFILE_ID)
 
  IF (IFILE_ID /= 0) THEN
    
    ! 1. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    IRET(1)=NF_INQ_VARDIMID(IFILE_ID,IVAR_ID,IDIMIDS(1:INDIMS))
    DO JDIM=1,INDIMS
         JRET=NF_INQ_DIMLEN(IFILE_ID,IDIMIDS(JDIM),IDIMLEN(JDIM))
    ENDDO
    ALLOCATE(ZAUX(IDIMLEN(1),IDIMLEN(2)))
    ALLOCATE(ZTAB_2D(IDIMLEN(2),IDIMLEN(1)))
    IF (LMASK) THEN
        CALL UNPACK_SAME_RANK(NMASK,PFIELD,ZAUX)
    ELSE 
        ZAUX(:,:)=PFIELD(:,:) 
    ENDIF
    ZTAB_2D(:,:) = TRANSPOSE ( ZAUX(:,:) )
    DEALLOCATE ( ZAUX )
    
    ! 2. Put variable
    !----------------------------
    IF (LPARTW) THEN
            ! write partially a time-matrix. 
            ! Have to find which of the dimension is the time dimension
            ALLOCATE(ISTART(INDIMS))
            ALLOCATE(ICOUNT(INDIMS))
            ALLOCATE(ISTRIDE(INDIMS))
            DO  JDIM=1,INDIMS
                 IRET=NF_INQ_DIMNAME(IFILE_ID,IDIMIDS(JDIM),YOUT)
                 IF ((INDEX(YOUT,'time') > 0).OR.(INDEX(YOUT,'TIME') >0) &
                     .OR.(INDEX(YOUT,'Time')>0.)) THEN 
                        ISTART(JDIM)=XSTARTW
                        ICOUNT(JDIM)=XCOUNTW
                        ISTRIDE(JDIM)=XSTRIDE
                   ELSE
                        ISTART(JDIM)=1
                        ICOUNT(JDIM)=IDIMLEN(JDIM)
                        ISTRIDE(JDIM)=1
                ENDIF

            ENDDO
      IRET(2)=NF_PUT_VARS_DOUBLE(IFILE_ID,IVAR_ID,ISTART,ICOUNT,ISTRIDE,ZTAB_2D)
       DEALLOCATE(ISTART)
       DEALLOCATE(ICOUNT)
       DEALLOCATE(ISTRIDE)
      ELSE
      IRET(2)=NF_PUT_VAR_DOUBLE(IFILE_ID,IVAR_ID,ZTAB_2D)
      CALL HANDLE_ERR(IRET(2),'X2')
    ENDIF

    DEALLOCATE(ZTAB_2D)

    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX2_OL',1,ZHOOK_HANDLE)
!
!

! IF (KRESP /=0) THEN
!    CALL GET_LUOUT('OFFLIN',ILUOUT)
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'WARNING'
!    WRITE(ILUOUT,*) '-------'
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'error when writing article ', HREC,'KRESP=',KRESP
!    WRITE(ILUOUT,*) ' '
! END IF
!  
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFX2_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFN0_OL(HREC,KFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEN0 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KFIELD   ! the integer scalar to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT
!
!
!*      0.2   Declarations of local variables
!
INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(4) :: IRET
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
!----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_SURFN0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE_WRITE(HREC,IFILE_ID)
 
  IF (IFILE_ID /= 0) THEN
        
    ! 1. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 2. Get variable
    !----------------------------
    IRET(2)=NF_PUT_VAR_INT(IFILE_ID,IVAR_ID,KFIELD)
    
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN0_OL',1,ZHOOK_HANDLE)

     

!  IF (KRESP /=0) THEN
!     CALL GET_LUOUT('OFFLIN',ILUOUT)
!     WRITE(ILUOUT,*) ' '
!     WRITE(ILUOUT,*) 'WARNING'
!     WRITE(ILUOUT,*) '-------'
!     WRITE(ILUOUT,*) ' '
!     WRITE(ILUOUT,*) 'error when writing article ', HREC,'KRESP=',KRESP
!     WRITE(ILUOUT,*) ' '
!  ENDIF
!
!
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFN1_OL(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEN0 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
INTEGER, DIMENSION(KL), INTENT(IN)  :: KFIELD   ! the integer scalar to be read
INTEGER,                INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(IN)  :: HCOMMENT
CHARACTER(LEN=1),    INTENT(IN) :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.
!
!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(KL) :: ZFIELD 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN1_OL',0,ZHOOK_HANDLE)
ZFIELD=FLOAT(KFIELD)
CALL WRITE_SURFX1_OL(HREC,KL,ZFIELD,KRESP,HCOMMENT,HDIR)
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN1_OL',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFN1_OL
!

!     #############################################################
      SUBROUTINE WRITE_SURFC0_OL(HREC,HFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEC0* - routine to read a STRING
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEC0 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
CHARACTER(LEN=40),  INTENT(IN)  :: HFIELD   ! the integer scalar to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=100):: YFIELD
INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(4) :: IRET
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
!----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
CALL OL_FIND_FILE_WRITE(HREC,IFILE_ID)
 
  IF (IFILE_ID /= 0) THEN
    
    ! 1. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 2. Get variable
    !----------------------------
    YFIELD=HFIELD(:LEN_TRIM(HFIELD))
    IRET(2)=NF_PUT_VAR_TEXT(IFILE_ID,IVAR_ID,YFIELD)
    
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_OL',1,ZHOOK_HANDLE)

     

!  IF (KRESP /=0) THEN
!     CALL GET_LUOUT('OFFLIN',ILUOUT)
!     WRITE(ILUOUT,*) ' '
!     WRITE(ILUOUT,*) 'WARNING'
!     WRITE(ILUOUT,*) '-------'
!     WRITE(ILUOUT,*) ' '
!     WRITE(ILUOUT,*) 'error when writing article ', HREC,'KRESP=',KRESP
!     WRITE(ILUOUT,*) ' '
!  ENDIF
!
!
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFC0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFL1_OL(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
!     #############################################################
!
!!****  *WRITEL1* - routine to read a logical array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITEL1 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------

!    
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODI_HANDLE_ERR
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),         INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN) :: KL       ! number of points
LOGICAL, DIMENSION(KL),   INTENT(IN) :: OFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(IN) :: HCOMMENT
CHARACTER(LEN=1),    INTENT(IN) :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=1), DIMENSION(:), ALLOCATABLE :: YTAB_1D  ! work array read in the file


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(1) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!

IF (LHOOK) CALL DR_HOOK('WRITE_SURFL1_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE_WRITE(HREC,IFILE_ID)
 
  IF (IFILE_ID /= 0) THEN
        
    ! 1. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    IRET(1)=NF_INQ_VARDIMID(IFILE_ID,IVAR_ID,IDIMIDS)
    DO JDIM=1,INDIMS
         JRET=NF_INQ_DIMLEN(IFILE_ID,IDIMIDS(JDIM),IDIMLEN(JDIM))
    ENDDO
    ALLOCATE(YTAB_1D(IDIMLEN(1)))
    DO JRET=1,IDIMLEN(1)
       IF (OFIELD(JRET)) THEN
                YTAB_1D(JRET) ='T'
          ELSE
                YTAB_1D(JRET) ='F'
       ENDIF
    ENDDO
    
    ! 2. Put variable
    !----------------------------
    IRET(1)=NF_PUT_VAR_TEXT(IFILE_ID,IVAR_ID,YTAB_1D)
    CALL HANDLE_ERR(IRET(1),'L1')

    DEALLOCATE(YTAB_1D)

    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,1
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFL1_OL',1,ZHOOK_HANDLE)
!
!

! IF (KRESP /=0) THEN
!    CALL GET_LUOUT('OFFLIN',ILUOUT)
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'WARNING'
!    WRITE(ILUOUT,*) '-------'
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'error when writing article ', HREC,'KRESP=',KRESP
!    WRITE(ILUOUT,*) ' '
! END IF
!  


!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL1_OL
!
!
!     #############################################################
      SUBROUTINE WRITE_SURFL0_OL(HREC,OFIELD,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITEL0* - routine to read a logical
!!
!!    PURPOSE
!!    -------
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------

!    
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODI_HANDLE_ERR
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN) :: HREC     ! name of the article to be read
LOGICAL,             INTENT(IN) :: OFIELD   ! array containing the data field
INTEGER,             INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN) :: HCOMMENT

!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=1)  :: YFIELD   ! work array read in the file


INTEGER :: IVAR_ID,IFILE_ID,JRET
INTEGER,DIMENSION(2) :: IRET
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!

IF (LHOOK) CALL DR_HOOK('WRITE_SURFL0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE_WRITE(HREC,IFILE_ID)
 
  IF (IFILE_ID /= 0) THEN
        
    ! 1. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IF (OFIELD) THEN
      YFIELD ='T'
    ELSE
      YFIELD ='F'
    ENDIF
    
    ! 2. Put variable
    !----------------------------
    IRET(1)=NF_PUT_VAR_TEXT(IFILE_ID,IVAR_ID,YFIELD)
    CALL HANDLE_ERR(IRET(1),'L0')

    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,1
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFL0_OL',1,ZHOOK_HANDLE)
!
!

! IF (KRESP /=0) THEN
!    CALL GET_LUOUT('OFFLIN',ILUOUT)
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'WARNING'
!    WRITE(ILUOUT,*) '-------'
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'error when writing article ', HREC,'KRESP=',KRESP
!    WRITE(ILUOUT,*) ' '
! END IF
!  


!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_SURFL0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFT0_OL(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *WRITET0* - routine to read a NETCDF  date_time scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITET0 is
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
!!      V. MASSON      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     18/08/97
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
USE MODD_TYPE_DATE_SURF
USE MODI_OL_FIND_FILE_WRITE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK
USE PARKIND1 ,ONLY : JPRB
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KYEAR    ! year
INTEGER,            INTENT(IN)  :: KMONTH   ! month
INTEGER,            INTENT(IN)  :: KDAY     ! day
REAL,               INTENT(IN)  :: PTIME    ! time
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT
!
!*      0.2   Declarations of local variables
!
INTEGER,DIMENSION(3) :: ITDATE  ! work array read in the file


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS,JWRK
INTEGER,DIMENSION(1) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(4) :: IRET
CHARACTER(LEN=16)              :: YRECFM    ! Name of the article to be written
INTEGER :: JLEN
INTEGER              :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!

IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_OL',0,ZHOOK_HANDLE)
KRESP=0

DO JWRK=1,2
  IF (JWRK == 1) THEN 
          YRECFM=TRIM(HREC)//'-TDATE'
          JLEN=3
       ELSE
          YRECFM=TRIM(HREC)//'-TIME'
          JLEN=1
  ENDIF
! 0. find filename
! -----------------
  CALL OL_FIND_FILE_WRITE(YRECFM,IFILE_ID)
 
  IF (IFILE_ID /= 0) THEN
        
    ! 1. Find id of the variable
    !----------------------------
    IRET(1+(JWRK-1)*2)=NF_INQ_VARID   (IFILE_ID,YRECFM,IVAR_ID)
     IF (JWRK == 1) THEN 
          ITDATE(1)=KYEAR
          ITDATE(2)=KMONTH
          ITDATE(3)=KDAY
          IRET(JWRK)=NF_PUT_VAR_INT(IFILE_ID,IVAR_ID,ITDATE)
       ELSE
          JLEN=1
          IRET(JWRK)=NF_PUT_VAR_DOUBLE(IFILE_ID,IVAR_ID,PTIME)
     ENDIF

    
    ! 2. PUT variable
    !----------------------------


    !
    !
 ENDIF
ENDDO

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF (IFILE_ID==0.OR.IRET(JRET).NE.NF_NOERR) KRESP=1
ENDDO
IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_OL',1,ZHOOK_HANDLE)
!   IF (KRESP /=0) THEN
!    CALL GET_LUOUT('OFFLIN',ILUOUT)
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'WARNING'
!    WRITE(ILUOUT,*) '-------'
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'error when writing article ', YRECFM,'KRESP=',KRESP
!    WRITE(ILUOUT,*) ' '
!  ENDIF
END SUBROUTINE WRITE_SURFT0_OL
