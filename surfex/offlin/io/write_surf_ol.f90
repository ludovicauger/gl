!     #############################################################
      SUBROUTINE WRITE_SURFX0_OL(HREC,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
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
CHARACTER(LEN=100):: YFILE          ! filename
INTEGER :: IVAR_ID,IFILE_ID,JRET,IVAL,ITYPE,INDIMS
INTEGER,DIMENSION(4) :: IRET
INTEGER              :: ILUOUT


  
!----------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 3. Put variable
    !----------------------------
    IRET(2)=NF_PUT_VAR_DOUBLE (IFILE_ID,IVAR_ID,PFIELD)

    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO

     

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
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFX0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFX1_OL(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODI_UNPACK_SAME_RANK
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XSTRIDE,LPARTW,XSTARTW,XCOUNTW
USE MODI_HANDLE_ERR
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

!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
    
    ! 2. Find id of the variable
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
    
    ! 3. Put variable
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
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO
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
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX1_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFX1_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFX2_OL(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XSTRIDE,LPARTW,XSTARTW,XCOUNTW
USE MODI_UNPACK_SAME_RANK
USE MODI_HANDLE_ERR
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

CHARACTER(LEN=100):: YFILE,YOUT          ! filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(3) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET
INTEGER              :: ILUOUT

!
!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX2_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
     
    
    ! 2. Find id of the variable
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
    
    ! 3. Put variable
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
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO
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
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX2_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFX2_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFN0_OL(HREC,KFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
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
CHARACTER(LEN=100):: YFILE          ! filename
INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(4) :: IRET
INTEGER              :: ILUOUT


  
!----------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 3. Get variable
    !----------------------------
    IRET(2)=NF_PUT_VAR_INT(IFILE_ID,IVAR_ID,KFIELD)
    
    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO

     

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
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFN0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFN1_OL(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!----------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN1_OL',0,ZHOOK_HANDLE)
ZFIELD=FLOAT(KFIELD)
CALL WRITE_SURFX1_OL(HREC,KL,ZFIELD,KRESP,HCOMMENT,HDIR)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN1_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFN1_OL
!

!     #############################################################
      SUBROUTINE WRITE_SURFC0_OL(HREC,HFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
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
CHARACTER(LEN=100):: YFILE          ! filename
CHARACTER(LEN=100):: YFIELD
INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(4) :: IRET
INTEGER              :: ILUOUT
  
!----------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 3. Get variable
    !----------------------------
    YFIELD=HFIELD(:LEN_TRIM(HFIELD))
    IRET(2)=NF_PUT_VAR_TEXT(IFILE_ID,IVAR_ID,YFIELD)
    
    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO

     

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
IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFC0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFL1_OL(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODI_HANDLE_ERR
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

CHARACTER(LEN=100):: YFILE          ! Filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(1) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET
INTEGER              :: ILUOUT

!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFL1_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
    
    ! 2. Find id of the variable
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
    
    ! 3. Put variable
    !----------------------------
    IRET(1)=NF_PUT_VAR_TEXT(IFILE_ID,IVAR_ID,YTAB_1D)
    CALL HANDLE_ERR(IRET(1),'L1')

    DEALLOCATE(YTAB_1D)


    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,1
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO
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
IF (LHOOK) CALL DR_HOOK('WRITE_SURFL1_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFL1_OL
!
!
!     #############################################################
      SUBROUTINE WRITE_SURFL0_OL(HREC,OFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
USE MODI_HANDLE_ERR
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

CHARACTER(LEN=100):: YFILE          ! Filename


INTEGER :: IVAR_ID,IFILE_ID,JRET
INTEGER,DIMENSION(2) :: IRET
INTEGER              :: ILUOUT

!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFL0_OL',0,ZHOOK_HANDLE)
KRESP=0

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IF (OFIELD) THEN
      YFIELD ='T'
    ELSE
      YFIELD ='F'
    ENDIF
    
    ! 3. Put variable
    !----------------------------
    IRET(1)=NF_PUT_VAR_TEXT(IFILE_ID,IVAR_ID,YFIELD)
    CALL HANDLE_ERR(IRET(1),'L0')

    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,1
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO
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
IF (LHOOK) CALL DR_HOOK('WRITE_SURFL0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFL0_OL
!
!     #############################################################
      SUBROUTINE WRITE_SURFT0_OL(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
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

CHARACTER(LEN=100):: YFILE          ! Filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS,JWRK
INTEGER,DIMENSION(1) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(4) :: IRET
CHARACTER(LEN=16)              :: YRECFM    ! Name of the article to be written
INTEGER :: JLEN
INTEGER              :: ILUOUT

!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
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
  CALL OL_FIND_FILE(YRECFM,YFILE,'OUT')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_WRITE,IFILE_ID)
    
    ! 2. Find id of the variable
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

    
    ! 3. PUT variable
    !----------------------------


    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
    !
 ENDIF
ENDDO

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KRESP=1
  ENDIF
ENDDO
!   IF (KRESP /=0) THEN
!    CALL GET_LUOUT('OFFLIN',ILUOUT)
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'WARNING'
!    WRITE(ILUOUT,*) '-------'
!    WRITE(ILUOUT,*) ' '
!    WRITE(ILUOUT,*) 'error when writing article ', YRECFM,'KRESP=',KRESP
!    WRITE(ILUOUT,*) ' '
!  ENDIF
IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFT0_OL
