MODULE MODI_READ_GR_SNOW 
!
INTERFACE
!
      SUBROUTINE READ_GR_SNOW(HPROGRAM,HSURFTYPE,       &
                               KLU,KPATCH,TPSNOW,HDIR  ) 
!
!
!*       0.1   declarations of arguments
!
USE MODD_TYPE_SNOW
!
CHARACTER(LEN=6),   INTENT(IN)           :: HPROGRAM  ! calling program
CHARACTER (LEN=*),  INTENT(IN)           :: HSURFTYPE ! generic name used for
                                                      ! snow characteristics
                                                      ! storage in file
INTEGER,            INTENT(IN)           :: KLU       ! horizontal size of snow var.
INTEGER,            INTENT(IN)           :: KPATCH    ! number of tiles
TYPE(SURF_SNOW)                          :: TPSNOW    ! snow characteristics
CHARACTER (LEN=1),  INTENT(IN), OPTIONAL :: HDIR      ! type of reading
!                                                     ! HDIR = 'A' : entire field on All processors
!                                                     ! HDIR = 'H' : distribution on each processor
!
!
END SUBROUTINE READ_GR_SNOW
!
!
!
END INTERFACE
!
!
!
END MODULE MODI_READ_GR_SNOW 
!
!
!
!     ##########################################################
      SUBROUTINE READ_GR_SNOW(HPROGRAM,HSURFTYPE,       &
                               KLU,KPATCH,TPSNOW,HDIR  ) 
!     ##########################################################
!
!!****  *READ_GR_SNOW* - routine to read snow surface fields
!!
!!    PURPOSE
!!    -------
!       Initialize snow surface fields.
!
!!**  METHOD
!!    ------
!!    
!!    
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
!!
!!    AUTHOR
!!    ------
!!	V. Masson       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       20/01/99
!       F.solmon       06/00 adaptation for patch
!       V.Masson       01/03 new version of ISBA
!       B. Decharme    2008  If no WSNOW, WSNOW = XUNDEF
!-----------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!
USE MODD_TYPE_SNOW
!
USE MODI_READ_SURF
USE MODI_TOWN_PRESENCE
!
USE MODI_ALLOCATE_GR_SNOW
!
USE MODD_SURF_PAR, ONLY : XUNDEF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)           :: HPROGRAM  ! calling program
CHARACTER (LEN=*),  INTENT(IN)           :: HSURFTYPE ! generic name used for
                                                      ! snow characteristics
                                                      ! storage in file
INTEGER,            INTENT(IN)           :: KLU       ! horizontal size of snow var.
INTEGER,            INTENT(IN)           :: KPATCH    ! number of tiles
TYPE(SURF_SNOW)                          :: TPSNOW    ! snow characteristics
CHARACTER (LEN=1),  INTENT(IN), OPTIONAL :: HDIR      ! type of reading
!                                                     ! HDIR = 'A' : entire field on All processors
!                                                     ! HDIR = 'H' : distribution on each processor
!
!
!*       0.2   declarations of local variables
!
INTEGER             :: IRESP               ! Error code after redding
CHARACTER(LEN=16)   :: YRECFM              ! Name of the article to be read
!
CHARACTER (LEN=100) :: YFMT                ! format for writing
INTEGER             :: ISURFTYPE_LEN       ! 
LOGICAL             :: GSNOW               ! snow written in the file
LOGICAL             :: GTOWN               ! town variables written in the file
INTEGER             :: JLAYER              ! loop counter
REAL, DIMENSION(:,:),ALLOCATABLE  :: ZWORK ! 2D array to write data in file
CHARACTER(LEN=1)    :: YDIR                ! type of reading
CHARACTER(LEN=4)    :: YNLAYER     !Format depending on the number of layers
INTEGER             :: IVERSION, IBUGFIX
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_GR_SNOW:READ_GR_SNOW',0,ZHOOK_HANDLE)
YDIR = 'H'
IF (PRESENT(HDIR)) YDIR = HDIR
!
!-------------------------------------------------------------------------------
CALL READ_SURF(HPROGRAM,'VERSION',IVERSION,IRESP)
CALL READ_SURF(HPROGRAM,'BUG',IBUGFIX,IRESP)
!-------------------------------------------------------------------------------
!
!*      0.  Tests for urban snow if urban scheme exists
!           -------------------------------------------
!
IF (HSURFTYPE(1:2)=='RO' .OR. HSURFTYPE(1:2)=='GA') THEN
  CALL TOWN_PRESENCE(HPROGRAM,GTOWN)
  IF (.NOT. GTOWN) THEN
    TPSNOW%SCHEME='1-L'
    CALL ALLOCATE_GR_SNOW(TPSNOW,KLU,KPATCH)
    IF (LHOOK) CALL DR_HOOK('MODI_READ_GR_SNOW:READ_GR_SNOW',1,ZHOOK_HANDLE)
    RETURN
  END IF
END IF
!
!*       1.    Type of snow scheme
!              -------------------
!
ISURFTYPE_LEN=LEN_TRIM(HSURFTYPE)
IF (IVERSION <=2 .OR. (IVERSION==3 .AND. IBUGFIX<=4)) THEN
  WRITE(YFMT,'(A5,I1,A4)')     '(A5,A',ISURFTYPE_LEN,',A5)'
  WRITE(YRECFM,YFMT) 'SNOW_',HSURFTYPE,'_TYPE'
ELSE
  WRITE(YFMT,'(A5,I1,A4)')     '(A3,A',ISURFTYPE_LEN,',A5)'
  WRITE(YRECFM,YFMT) 'SN_',HSURFTYPE,'_TYPE'
END IF
!
CALL READ_SURF(HPROGRAM,YRECFM,TPSNOW%SCHEME,IRESP)
!
!
!*       1.ter Crocus maximum water holding capacity
!              -------------------------------------
!
CALL READ_LSNOW_NTEL(HPROGRAM)
!
!*       2.    Snow levels
!              -----------
!
!
IF (IVERSION <=2 .OR. (IVERSION==3 .AND. IBUGFIX<=4)) THEN
  WRITE(YFMT,'(A5,I1,A4)')     '(A5,A',ISURFTYPE_LEN,',A6)'
  WRITE(YRECFM,YFMT) 'SNOW_',HSURFTYPE,'_LAYER'
ELSE
  WRITE(YFMT,'(A5,I1,A4)')     '(A3,A',ISURFTYPE_LEN,',A2)'
  WRITE(YRECFM,YFMT) 'SN_',HSURFTYPE,'_N'
END IF
!
CALL READ_SURF(HPROGRAM,YRECFM,TPSNOW%NLAYER,IRESP)
IF (TPSNOW%NLAYER==0) THEN
  GSNOW = .FALSE.
ELSE
  GSNOW = .TRUE.
END IF
!
!-------------------------------------------------------------------------------
!
!*       3.    Allocations
!              -----------
!
!
CALL ALLOCATE_GR_SNOW(TPSNOW,KLU,KPATCH)
!
IF (.NOT. GSNOW) THEN
  IF (LHOOK) CALL DR_HOOK('MODI_READ_GR_SNOW:READ_GR_SNOW',1,ZHOOK_HANDLE)
  RETURN
END IF
!-------------------------------------------------------------------------------
!
!*       4.    Snow reservoir
!              --------------
!
ALLOCATE(ZWORK(SIZE(TPSNOW%WSNOW,1),SIZE(TPSNOW%WSNOW,3)))
!
DO JLAYER = 1,TPSNOW%NLAYER
!
   YNLAYER='I1.1'
   IF (JLAYER>9) YNLAYER='I2.2'
!   
   IF (TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='EBA' .OR. TPSNOW%SCHEME=='3-L' &
    .OR. TPSNOW%SCHEME=='CRO') THEN 
!
      WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
      WRITE(YRECFM,YFMT) 'WSNOW_',HSURFTYPE,JLAYER
      CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
      TPSNOW%WSNOW(:,JLAYER,:)=ZWORK
   END IF
!
!*       5.    Snow density
!              ------------
!
   IF (TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='EBA' .OR. TPSNOW%SCHEME=='3-L' &
    .OR. TPSNOW%SCHEME=='CRO') THEN 
      WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
      WRITE(YRECFM,YFMT) 'RSNOW_',HSURFTYPE,JLAYER
      CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
      TPSNOW%RHO(:,JLAYER,:)=ZWORK
      WHERE(TPSNOW%WSNOW(:,JLAYER,:)==0.0)TPSNOW%RHO(:,JLAYER,:)=XUNDEF
   END IF
!
!*       6.    Snow temperature
!              ----------------
!
  IF (TPSNOW%SCHEME=='1-L') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'TSNOW_',HSURFTYPE,JLAYER  
    CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
    TPSNOW%T(:,JLAYER,:)=ZWORK
  END IF
!
!*       7.    Heat content
!              ------------
!
  IF (TPSNOW%SCHEME=='3-L' .OR. TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'HSNOW_',HSURFTYPE,JLAYER
    CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
    TPSNOW%HEAT(:,JLAYER,:)=ZWORK
  END IF
!
!*       8.    Snow Gran1
!              ------------
!
  IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A7,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SGRAN1_',HSURFTYPE,JLAYER
    CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
    TPSNOW%GRAN1(:,JLAYER,:)=ZWORK
  END IF
!
!*       9.    Snow Gran2
!              ------------
!
  IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A7,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SGRAN2_',HSURFTYPE,JLAYER
    CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
    TPSNOW%GRAN2(:,JLAYER,:)=ZWORK
  END IF
!
!*       9.    Historical parameter
!              -------------------
!
 IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SHIST_',HSURFTYPE,JLAYER
    CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
    TPSNOW%HIST(:,JLAYER,:)=ZWORK
  END IF
!
!*       9.    Age parameter
!              -------------------
!
 IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A5,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SAGE_',HSURFTYPE,JLAYER
    CALL READ_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HDIR=YDIR)
    TPSNOW%AGE(:,JLAYER,:)=ZWORK
  END IF
!-------------------------------------------------------------------------------
!
END DO
!
DEALLOCATE(ZWORK)
!-------------------------------------------------------------------------------
!
!*       8.    Albedo
!              ------
!
IF (TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='EBA' .OR. TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='3-L' &
 .OR. TPSNOW%SCHEME=='CRO') THEN 
  WRITE(YFMT,'(A5,I1,A1)')     '(A6,A',ISURFTYPE_LEN,')'
  WRITE(YRECFM,YFMT) 'ASNOW_',HSURFTYPE
CALL READ_SURF(HPROGRAM,YRECFM,TPSNOW%ALB(:,:),IRESP,HDIR=YDIR)
END IF
IF (LHOOK) CALL DR_HOOK('MODI_READ_GR_SNOW:READ_GR_SNOW',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_GR_SNOW
