!##################
MODULE MODI_READ_SURFX1_OL
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##################
!
  INTERFACE
!
     SUBROUTINE READ_SURFX1_OL(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KL       ! number of points
REAL, DIMENSION(KL),INTENT(OUT) :: PFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),   INTENT(IN)  :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.


!
END SUBROUTINE READ_SURFX1_OL
!
END INTERFACE
!
END MODULE MODI_READ_SURFX1_OL
!
!     #############################################################
      SUBROUTINE READ_SURFX0_OL(HREC,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX0* - routine to read a real scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READX0 is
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
!!      F. Habets      *METEO-FRANCE*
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
IMPLICIT NONE
INCLUDE "netcdf.inc"
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
REAL,               INTENT(OUT) :: PFIELD   ! the real scalar to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=100):: YFILE          ! filename
INTEGER :: IVAR_ID,IFILE_ID,JRET,IVAL,ITYPE,INDIMS
INTEGER,DIMENSION(4) :: IRET
!----------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARTYPE (IFILE_ID,IVAR_ID,ITYPE)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    
    ! 3. Get variable
    !----------------------------
    IRET(2)=NF_GET_VAR_DOUBLE(IFILE_ID,IVAR_ID,PFIELD)
    
    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((PFIELD==XUNDEF).OR.(YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             PFIELD=XUNDEF
             KRESP=1
  ENDIF
ENDDO

     

  IF (KRESP /=0) THEN
!    WRITE(*,*) ' '
!    WRITE(*,*) 'WARNING'
!    WRITE(*,*) '-------'
!    WRITE(*,*) ' '
     WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
     CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!    WRITE(*,*) 'default value is used'
!    WRITE(*,*) ' '
  ENDIF

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX0_OL
!
!     #############################################################
      SUBROUTINE READ_SURFX1_OL(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX1* - routine to fill a real 1D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READ_SURFX1 is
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
!!      F. Habets      *METEO-FRANCE*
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
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XCOUNT,XSTRIDE,LPARTR
USE MODI_PACK_SAME_RANK
!
IMPLICIT NONE
INCLUDE "netcdf.inc"
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KL       ! number of points
REAL, DIMENSION(KL),INTENT(OUT) :: PFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),   INTENT(IN)  :: HDIR     ! type of field :
                                            ! 'H' : field with
                                            !       horizontal spatial dim.
                                            ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(:), ALLOCATABLE :: ZTAB_1D  ! work array read in the file

CHARACTER(LEN=100):: YFILE,YOUT          ! Filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(2) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET

INTEGER,DIMENSION(:),ALLOCATABLE :: ISTART,ICOUNT,ISTRIDE

!-------------------------------------------------------------------------------
!!
!print *,'Read X1' ,HREC

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    IRET(1)=NF_INQ_VARDIMID(IFILE_ID,IVAR_ID,IDIMIDS(1:INDIMS))
    DO JDIM=1,INDIMS
         JRET=NF_INQ_DIMLEN(IFILE_ID,IDIMIDS(JDIM),IDIMLEN(JDIM))
    ENDDO
    ALLOCATE(ZTAB_1D(IDIMLEN(1)))
    
    ! 3. Get variable
    !----------------------------
    IF  (LPARTR) THEN
             ! write partially a time-matrix. 
            ! Have to find which of the dimension is the time dimension
            ALLOCATE(ISTART(INDIMS))
            ALLOCATE(ICOUNT(INDIMS))
            ALLOCATE(ISTRIDE(INDIMS))
            DO  JDIM=1,INDIMS
                 IRET=NF_INQ_DIMNAME(IFILE_ID,IDIMIDS(JDIM),YOUT)
                 IF ((INDEX(YOUT,'time') > 0).OR.(INDEX(YOUT,'TIME') >0) &
                    .OR.(INDEX(YOUT,'Time')>0.)) THEN
                        ISTART(JDIM)=XSTART
                        ICOUNT(JDIM)=XCOUNT
                        ISTRIDE(JDIM)=XSTRIDE
                   ELSE
                        ISTART(JDIM)=1
                        ICOUNT(JDIM)=IDIMLEN(JDIM)
                        ISTRIDE(JDIM)=1
                ENDIF
            ENDDO

!            print *,'RX1, use START, ISTART=',ISTART
!            print *,'RX1, use START, ICOUNT=',ICOUNT
!            print *,'RX1, use START, ISTRIDE=',ISTRIDE
            IRET(1)=NF_GET_VARS_DOUBLE(IFILE_ID,IVAR_ID,ISTART,ICOUNT,ISTRIDE,ZTAB_1D)
            DEALLOCATE(ISTART)
            DEALLOCATE(ICOUNT)
            DEALLOCATE(ISTRIDE)

     ELSE
!      print*,'GET_VAR'
      IRET(1)=NF_GET_VAR_DOUBLE(IFILE_ID,IVAR_ID,ZTAB_1D)
    ENDIF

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
             PFIELD=XUNDEF
             KRESP=1
      ELSE
         IF (MINVAL(ZTAB_1D)==XUNDEF) THEN 
                 KRESP=1
                 PFIELD=XUNDEF
         ENDIF
  ENDIF
ENDDO
!
!

 IF (KRESP /=0) THEN
!
!   WRITE(*,*) ' '
!   WRITE(*,*) 'WARNING OL_X1'
!   WRITE(*,*) '-------'
!   WRITE(*,*) ' '
    WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
    CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!   WRITE(*,*) 'default value may be used, who knows???'
!   WRITE(*,*) ' '
 ELSE
   IF (LMASK) THEN
        CALL PACK_SAME_RANK(NMASK,ZTAB_1D,PFIELD)
    ELSE 
        PFIELD(:)=ZTAB_1D(:) 
   ENDIF
 END IF

 IF (ALLOCATED(ZTAB_1D))   DEALLOCATE(ZTAB_1D)
!  
!print *,'FIn Read X1'


!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX1_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX1_OL
!
!     #############################################################
      SUBROUTINE READ_SURFX2_OL(HREC,KL1,KL2,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX2* - routine to fill a real 2D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READ_SURFX2 is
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
!!      F. Habets      *METEO-FRANCE*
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
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XCOUNT,XSTRIDE,LPARTR
USE MODI_PACK_SAME_RANK
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN)  :: KL1      ! number of points
INTEGER,                  INTENT(IN)  :: KL2      ! 2nd dimension
REAL, DIMENSION(KL1,KL2), INTENT(OUT) :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),         INTENT(IN)  :: HDIR     ! type of field :
                                                  ! 'H' : field with
                                                  !       horizontal spatial dim.
                                                  ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZTAB_2D  ! work array read in the file
INTEGER, DIMENSION(:), ALLOCATABLE :: ISTART,ISTRIDE,ICOUNT

CHARACTER(LEN=100):: YFILE,YOUT          ! filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(3) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET

!
!-------------------------------------------------------------------------------
!

!print *,'Read X2'

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX2_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    IRET(1)=NF_INQ_VARDIMID(IFILE_ID,IVAR_ID,IDIMIDS(1:INDIMS))
    DO JDIM=1,INDIMS
         JRET=NF_INQ_DIMLEN(IFILE_ID,IDIMIDS(JDIM),IDIMLEN(JDIM))
    ENDDO
    

    ! 3. Get variable
    !----------------------------
    IF (LPARTR) THEN
             ! write partially a time-matrix. 
            ! Have to find which of the dimension is the time dimension
            ALLOCATE(ISTART(INDIMS))
            ALLOCATE(ICOUNT(INDIMS))
            ALLOCATE(ISTRIDE(INDIMS))
            DO  JDIM=1,INDIMS
                 IRET=NF_INQ_DIMNAME(IFILE_ID,IDIMIDS(JDIM),YOUT)
                 IF ((INDEX(YOUT,'time') > 0).OR.(INDEX(YOUT,'TIME') >0) &
                    .OR.(INDEX(YOUT,'Time')>0.)) THEN
                        ISTART(JDIM)=XSTART
                        ICOUNT(JDIM)=XCOUNT
                        ISTRIDE(JDIM)=XSTRIDE
                   ELSE
                        ISTART(JDIM)=1
                        ICOUNT(JDIM)=IDIMLEN(JDIM)
                        ISTRIDE(JDIM)=1
                ENDIF
            ENDDO
!           print *,'RX2, use START, ISTART=',ISTART
!           print *,'RX2, use START, ICOUNT=',ICOUNT
!           print *,'RX2, use START, ISTRIDE=',ISTRIDE

            ALLOCATE(ZTAB_2D(ICOUNT(1),ICOUNT(2)))

           IRET(2)=NF_GET_VARS_DOUBLE(IFILE_ID,IVAR_ID,ISTART,ICOUNT,ISTRIDE,ZTAB_2D)
            DEALLOCATE(ISTART)
            DEALLOCATE(ICOUNT)
            DEALLOCATE(ISTRIDE)

      ELSE
           ALLOCATE(ZTAB_2D(IDIMLEN(1),IDIMLEN(2)))
           IRET(2)=NF_GET_VAR_DOUBLE(IFILE_ID,IVAR_ID,ZTAB_2D)
    ENDIF

!    print *,'RX2 ',HREC,ZTAB_2D
   ! print *,'MINVAL=',MINVAL(ZTAB_2D),'IRET=',IRET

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
             PFIELD=XUNDEF
             KRESP=1
      ELSE
         IF (MINVAL(ZTAB_2D)==XUNDEF) THEN 
                 KRESP=1
                 PFIELD=XUNDEF
         ENDIF
  ENDIF
ENDDO
!
!

 IF (KRESP /=0) THEN
!
!   WRITE(*,*) ' '
!   WRITE(*,*) 'WARNING OL_X2'
!   WRITE(*,*) '-------'
!   WRITE(*,*) ' '
    WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
    CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!   WRITE(*,*) 'default value may be used, who knows???'
!   WRITE(*,*) ' '
 ELSE
         
   IF (LMASK) THEN
!       print *,'RX2 LMASK',LMASK,HREC,ZTAB_2D,PFIELD
        CALL PACK_SAME_RANK(NMASK,ZTAB_2D,PFIELD)
    ELSE 
        PFIELD(:,:)=ZTAB_2D(:,:) 
!       print *,'RX2 sans Mask ',HREC,ZTAB_2D,PFIELD
   ENDIF
 END IF
!  
 IF (ALLOCATED(ZTAB_2D))   DEALLOCATE(ZTAB_2D)


!print *,'Fin Read X2'
!

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX2_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX2_OL
!
!     #############################################################
      SUBROUTINE READ_SURFX3_OL(HREC,KL1,KL2,KL3,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX3* - routine to fill a real 2D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READ_SURFX3 is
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
!!      F. Habets      *METEO-FRANCE*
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
USE MODD_IO_SURF_OL, ONLY: LMASK,NMASK,XSTART,XCOUNT,XSTRIDE,LPARTR
USE MODI_PACK_SAME_RANK
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN)  :: KL1      ! number of points
INTEGER,                  INTENT(IN)  :: KL2      ! 2nd dimension
INTEGER,                  INTENT(IN)  :: KL3      ! 2nd dimension
REAL, DIMENSION(KL1,KL2,KL3), INTENT(OUT) :: PFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),         INTENT(IN)  :: HDIR     ! type of field :
                                                  ! 'H' : field with
                                                  !       horizontal spatial dim.
                                                  ! '-' : no horizontal dim.

!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZTAB_3D  ! work array read in the file
INTEGER, DIMENSION(:), ALLOCATABLE :: ISTART,ISTRIDE,ICOUNT

CHARACTER(LEN=100):: YFILE,YOUT          ! filename


INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(3) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET

!
!-------------------------------------------------------------------------------
!

!print *,'Read X3'

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX3_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    IRET(1)=NF_INQ_VARDIMID(IFILE_ID,IVAR_ID,IDIMIDS(1:INDIMS))
    DO JDIM=1,INDIMS
         JRET=NF_INQ_DIMLEN(IFILE_ID,IDIMIDS(JDIM),IDIMLEN(JDIM))
    ENDDO
    
    ! 3. Get variable
    !----------------------------
    IF (LPARTR) THEN
             ! write partially a time-matrix. 
            ! Have to find which of the dimension is the time dimension
            ALLOCATE(ISTART(INDIMS))
            ALLOCATE(ICOUNT(INDIMS))
            ALLOCATE(ISTRIDE(INDIMS))
            DO  JDIM=1,INDIMS
                 IRET=NF_INQ_DIMNAME(IFILE_ID,IDIMIDS(JDIM),YOUT)
                 IF ((INDEX(YOUT,'time') > 0).OR.(INDEX(YOUT,'TIME') >0) &
                    .OR.(INDEX(YOUT,'Time')>0.)) THEN
                        ISTART(JDIM)=XSTART
                        ICOUNT(JDIM)=XCOUNT
                        ISTRIDE(JDIM)=XSTRIDE
                   ELSE
                        ISTART(JDIM)=1
                        ICOUNT(JDIM)=IDIMLEN(JDIM)
                        ISTRIDE(JDIM)=1
                ENDIF
            ENDDO
!           print *,'RX2, use START, ISTART=',ISTART
!           print *,'RX2, use START, ICOUNT=',ICOUNT
!           print *,'RX2, use START, ISTRIDE=',ISTRIDE

            ALLOCATE(ZTAB_3D(ICOUNT(1),ICOUNT(2),ICOUNT(3)))

           IRET(2)=NF_GET_VARS_DOUBLE(IFILE_ID,IVAR_ID,ISTART,ICOUNT,ISTRIDE,ZTAB_3D)
            DEALLOCATE(ISTART)
            DEALLOCATE(ICOUNT)
            DEALLOCATE(ISTRIDE)

      ELSE
           ALLOCATE(ZTAB_3D(IDIMLEN(1),IDIMLEN(2),IDIMLEN(3)))
           IRET(2)=NF_GET_VAR_DOUBLE(IFILE_ID,IVAR_ID,ZTAB_3D)
    ENDIF

!    print *,'RX3 ',HREC,ZTAB_3D
   ! print *,'MINVAL=',MINVAL(ZTAB_3D),'IRET=',IRET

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
             PFIELD=XUNDEF
             KRESP=1
      ELSE
         IF (MINVAL(ZTAB_3D)==XUNDEF) THEN 
                 KRESP=1
                 PFIELD=XUNDEF
         ENDIF
  ENDIF
ENDDO
!
!

 IF (KRESP /=0) THEN
!
!   WRITE(*,*) ' '
!   WRITE(*,*) 'WARNING OL_X3'
!   WRITE(*,*) '-------'
!   WRITE(*,*) ' '
    WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
    CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!   WRITE(*,*) 'default value may be used, who knows???'
!   WRITE(*,*) ' '
 ELSE
         
   IF (LMASK) THEN
!       print *,'RX2 LMASK',LMASK,HREC,ZTAB_3D,PFIELD
        CALL PACK_SAME_RANK(NMASK,ZTAB_3D,PFIELD)
    ELSE 
        PFIELD(:,:,:)=ZTAB_3D(:,:,:) 
!       print *,'RX3 sans Mask ',HREC,ZTAB_3D,PFIELD
   ENDIF
 END IF
!  
 IF (ALLOCATED(ZTAB_3D))   DEALLOCATE(ZTAB_3D)


!print *,'Fin Read X3'
!

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX3_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX3_OL
!
!     #############################################################
      SUBROUTINE READ_SURFN0_OL(HREC,KFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READN0 is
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
!!      F. Habets      *METEO-FRANCE*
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
USE MODD_SURF_PAR,   ONLY: NUNDEF
!
!
IMPLICIT NONE
INCLUDE "netcdf.inc"
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(OUT) :: KFIELD   ! the integer scalar to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
!
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=100):: YFILE          ! filename
INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(4) :: IRET
!----------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFN0_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 3. Get variable
    !----------------------------
    IRET(2)=NF_GET_VAR_INT(IFILE_ID,IVAR_ID,KFIELD)
    
    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
DO JRET=1,2
  IF ((KFIELD==NUNDEF).OR.(YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(JRET).NE.NF_NOERR) THEN 
             KFIELD=NUNDEF
             KRESP=1
  ENDIF
ENDDO

     

  IF (KRESP /=0) THEN
!    WRITE(*,*) ' '
!    WRITE(*,*) 'WARNING'
!    WRITE(*,*) '-------'
!    WRITE(*,*) ' '
     WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
     CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!    WRITE(*,*) 'default value is used'
!    WRITE(*,*) ' '
  ENDIF
!
!
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFN0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFN0_OL
!     #############################################################
      SUBROUTINE READ_SURFN1_OL(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READN0 is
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
!!      F. Habets      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
USE MODI_READ_SURFX1_OL
!
!
IMPLICIT NONE

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
INTEGER, DIMENSION(KL), INTENT(OUT) :: KFIELD   ! the integer scalar to be read
INTEGER,                INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),       INTENT(IN)  :: HDIR     ! type of field :
                                                ! 'H' : field with
                                                !       horizontal spatial dim.
                                                ! '-' : no horizontal dim.
!
!
!*      0.2   Declarations of local variables
!
REAL, DIMENSION(SIZE(KFIELD)) :: ZFIELD
!----------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFN1_OL',0,ZHOOK_HANDLE)
CALL READ_SURFX1_OL(HREC,KL,ZFIELD,KRESP,HCOMMENT,HDIR)
KFIELD = NINT(ZFIELD)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFN1_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFN1_OL
!
!     #############################################################
      SUBROUTINE READ_SURFC0_OL(HREC,HFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READC0* - routine to read a STRING
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READC0 is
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
!!      F. Habets      *METEO-FRANCE*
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
CHARACTER(LEN=16),   INTENT(IN)  :: HREC     ! name of the article to be read
CHARACTER(LEN=40),   INTENT(OUT) :: HFIELD   ! the integer scalar to be read
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=100):: YFILE          ! filename
CHARACTER(LEN=100):: YFIELD   
INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(4) :: IRET
!----------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 3. Get variable
    !----------------------------
    IRET(2)=NF_GET_VAR_TEXT(IFILE_ID,IVAR_ID,YFIELD)
    HFIELD=YFIELD(:LEN_TRIM(YFIELD))
!    print *,'YFIELD=',YFIELD,'***'
!    print *,'HFIELD=',HFIELD,'***'
    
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

     

  IF (KRESP /=0) THEN
!    WRITE(*,*) ' '
!    WRITE(*,*) 'WARNING'
!    WRITE(*,*) '-------'
!    WRITE(*,*) ' '
     WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
     CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!    WRITE(*,*) 'default value may be used, who knows???'
!    WRITE(*,*) ' '
  ENDIF
!
!
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFC0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFC0_OL
!
!     #############################################################
      SUBROUTINE READ_SURFL1_OL(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READL1* - routine to read a logical array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READL1 is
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
!!      F. Habets      *METEO-FRANCE*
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
USE MODI_PACK_SAME_RANK
USE MODI_HANDLE_ERR
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                  INTENT(IN)  :: KL       ! number of points
LOGICAL, DIMENSION(KL),   INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),         INTENT(IN)  :: HDIR     ! type of field :
                                                  ! 'H' : field with
                                                  !       horizontal spatial dim.
                                                  ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=1), DIMENSION(:), ALLOCATABLE :: YTAB_1D  ! work array read in the file

CHARACTER(LEN=100):: YFILE          ! Filename

INTEGER, DIMENSION(:),    POINTER     :: IMASK    ! 1D mask to read only interesting

INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS
INTEGER,DIMENSION(1) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(2) :: IRET

!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    IRET(1)=NF_INQ_VARNDIMS(IFILE_ID,IVAR_ID,INDIMS)
    IRET(1)=NF_INQ_VARDIMID(IFILE_ID,IVAR_ID,IDIMIDS)
    DO JDIM=1,INDIMS
         JRET=NF_INQ_DIMLEN(IFILE_ID,IDIMIDS(JDIM),IDIMLEN(JDIM))
    ENDDO
    ALLOCATE(YTAB_1D(IDIMLEN(1)))
    
    ! 3. Get variable
    !----------------------------
    IRET(1)=NF_GET_VAR_TEXT(IFILE_ID,IVAR_ID,YTAB_1D)

    DO JRET=1,IDIMLEN(1)
       IF (YTAB_1D(JRET) =='T') OFIELD(JRET)=.TRUE.
       IF (YTAB_1D(JRET) =='F') OFIELD(JRET)=.FALSE.
    ENDDO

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

 IF (KRESP /=0) THEN
!
!   WRITE(*,*) ' '
!   WRITE(*,*) 'WARNING'
!   WRITE(*,*) '-------'
!   WRITE(*,*) ' '
    WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
    CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!   WRITE(*,*) 'default value may be used, who knows???'
!   WRITE(*,*) ' '
   ELSE
    DEALLOCATE(YTAB_1D)
 END IF
!  

!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFL1_OL
!
!
!     #############################################################
      SUBROUTINE READ_SURFL0_OL(HREC,OFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READL0* - routine to read a logical
!!
!!    PURPOSE
!!    -------
!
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
!!      F. Habets      *METEO-FRANCE*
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
CHARACTER(LEN=16),        INTENT(IN)  :: HREC     ! name of the article to be read
LOGICAL,                  INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,                  INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(OUT) :: HCOMMENT ! comment

!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=1)  :: YFIELD   ! work array read in the file

CHARACTER(LEN=100):: YFILE    ! Filename


INTEGER :: IVAR_ID,IFILE_ID, JRET
INTEGER,DIMENSION(2) :: IRET

!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

! 0. find filename
! -----------------
  CALL OL_FIND_FILE(HREC,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    IRET(1)=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    IRET(1)=NF_INQ_VARID   (IFILE_ID,HREC,IVAR_ID)
    
    ! 3. Get variable
    !----------------------------
    IRET(2)=NF_GET_VAR_TEXT(IFILE_ID,IVAR_ID,YFIELD)
    
    IF (YFIELD =='T') OFIELD=.TRUE.
    IF (YFIELD =='F') OFIELD=.FALSE.

    !
    !.4. Close NF file
    !--------------------
    JRET = NF_CLOSE(IFILE_ID)
    !
ENDIF

! 5. Check for errors
!--------------------
IF ((YFILE(:LEN_TRIM(YFILE))=='NONE').OR.IRET(1).NE.NF_NOERR) THEN 
           KRESP=1
ENDIF
!
!

 IF (KRESP /=0) THEN
!
!   WRITE(*,*) ' '
!   WRITE(*,*) 'WARNING'
!   WRITE(*,*) '-------'
!   WRITE(*,*) ' '
    WRITE(*,*) 'error when reading article ', HREC,'KRESP=',KRESP
    CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//HREC)
!   WRITE(*,*) 'default value may be used, who knows???'
!   WRITE(*,*) ' '
 END IF
!  

!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFL0_OL
!
!     #############################################################
      SUBROUTINE READ_SURFT0_OL(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READT0* - routine to read a NETCDF  date_time scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READT0 is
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
USE MODI_OL_FIND_FILE
USE MODD_SURF_PAR,   ONLY: XUNDEF
!
!
IMPLICIT NONE
INCLUDE "netcdf.inc"

!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),        INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                  INTENT(OUT) :: KYEAR    ! year
INTEGER,                  INTENT(OUT) :: KMONTH   ! month
INTEGER,                  INTENT(OUT) :: KDAY     ! day
REAL,                     INTENT(OUT) :: PTIME    ! time
INTEGER,                  INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),       INTENT(OUT) :: HCOMMENT ! comment

!
!*      0.2   Declarations of local variables
!
INTEGER, DIMENSION(3) :: ITDATE  ! work array read in the file
REAL:: ZTIME

CHARACTER(LEN=100):: YFILE          ! Filename

INTEGER, DIMENSION(:),    POINTER     :: IMASK    ! 1D mask to read only interesting

INTEGER :: IVAR_ID,IFILE_ID,JRET,JDIM,INDIMS,JWRK
INTEGER,DIMENSION(1) :: IDIMIDS,IDIMLEN
INTEGER,DIMENSION(4) :: IRET
CHARACTER(LEN=16)              :: YRECFM    ! Name of the article to be written

!-------------------------------------------------------------------------------
!

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_OL',0,ZHOOK_HANDLE)
KRESP=0
HCOMMENT = " "

DO JWRK=1,2
  IF (JWRK == 1) THEN 
          YRECFM=TRIM(HREC)//'-TDATE'
       ELSE
          YRECFM=TRIM(HREC)//'-TIME'
  ENDIF
! 0. find filename
! -----------------
  CALL OL_FIND_FILE(YRECFM,YFILE,'IN')
 
  IF (YFILE(:LEN_TRIM(YFILE)) /= 'NONE') THEN
    
    !1. Open file
    !------------
    JRET=NF_OPEN(YFILE,NF_NOWRITE,IFILE_ID)
    
    ! 2. Find id of the variable
    !----------------------------
    JRET=NF_INQ_VARID   (IFILE_ID,YRECFM,IVAR_ID)

    
    ! 3. Get variable
    !----------------------------

     IF (JWRK == 1) THEN 
          IRET(JWRK)=NF_GET_VAR_INT(IFILE_ID,IVAR_ID,ITDATE)
          KYEAR  = ITDATE(1)
          KMONTH = ITDATE(2)
          KDAY   = ITDATE(3)
       ELSE
          IRET(JWRK)=NF_GET_VAR_DOUBLE(IFILE_ID,IVAR_ID,PTIME)
     ENDIF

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
   IF (KRESP /=0) THEN
!   WRITE(*,*) ' '
!   WRITE(*,*) 'WARNING'
!   WRITE(*,*) '-------'
!   WRITE(*,*) ' '
    WRITE(*,*) 'error when reading article ',YRECFM,'KRESP=',KRESP
    CALL ABOR1_SFX('READ_SURF_OL: ERROR WHEN READING '//YRECFM)
!   WRITE(*,*) 'default value may be used, who knows???'
!   WRITE(*,*) ' '
  ENDIF
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_OL',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFT0_OL
