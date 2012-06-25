!      #####################
MODULE MODI_WRITESURF_GR_SNOW
!      #####################
!
INTERFACE
!
      SUBROUTINE WRITESURF_GR_SNOW(HPROGRAM,HSURFTYPE,       &
                               KPATCH,TPSNOW  ) 

USE MODD_TYPE_SNOW

CHARACTER (LEN=6),  INTENT(IN) :: HPROGRAM   ! program
!
CHARACTER (LEN=*),  INTENT(IN) :: HSURFTYPE  ! generic name used for
                                             ! snow characteristics
                                             ! storage in file
INTEGER,            INTENT(IN) :: KPATCH     ! number of tiles
TYPE(SURF_SNOW),        INTENT(IN) :: TPSNOW ! snow characteristics

END SUBROUTINE WRITESURF_GR_SNOW
!
END INTERFACE
!
END MODULE MODI_WRITESURF_GR_SNOW
!
!     ##########################################################
      SUBROUTINE WRITESURF_GR_SNOW(HPROGRAM,HSURFTYPE,KPATCH,TPSNOW  )
!     ##########################################################
!
!!****  *WRITESURF_GR_SNOW* - routine to write snow surface fields
!!
!!    PURPOSE
!!    -------
!       Writes snow surface fields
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
!!      Original      02/2003
!!     A. Bogatchev 09/2005 EBA snow option
!-----------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SNOW_PAR,   ONLY : LSNOW_NTEL
USE MODD_TYPE_SNOW
!
USE MODI_DETECT_FIELD
USE MODI_WRITE_SURF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   declarations of arguments
!
CHARACTER (LEN=6),  INTENT(IN) :: HPROGRAM   ! program
!
CHARACTER (LEN=*),  INTENT(IN) :: HSURFTYPE  ! generic name used for
                                             ! snow characteristics
                                             ! storage in file
!
INTEGER,            INTENT(IN) :: KPATCH     ! number of tiles

TYPE(SURF_SNOW),        INTENT(IN) :: TPSNOW ! snow characteristics
!
!
!*       0.2   declarations of local variables
!

INTEGER             :: JLAYER                     ! loop counter
INTEGER             :: JPATCH                     ! loop counter
INTEGER             :: IPATCH                     ! number of patch
INTEGER             :: ISURFTYPE_LEN              ! 
CHARACTER (LEN=100) :: YFMT                       ! format for writing
!
INTEGER            :: ILAYER            ! number of snow layers

REAL, DIMENSION(:,:),ALLOCATABLE  :: ZWORK      ! 2D array to write data in file
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
CHARACTER(LEN=100):: YCOMMENT       ! Comment string
!
CHARACTER(LEN=4) :: YNLAYER ! String depending on the number of layer : less
!than 10 or more

LOGICAL            :: GSNOW             ! T --> snow exists somewhere                                              ! 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_WRITESURF_GR_SNOW:WRITESURF_GR_SNOW',0,ZHOOK_HANDLE)
IPATCH = SIZE(TPSNOW%WSNOW,3)
!
!-------------------------------------------------------------------------------
!
!*       2.    Type of snow scheme
!              -------------------
!
ISURFTYPE_LEN=LEN_TRIM(HSURFTYPE)
WRITE(YFMT,'(A5,I1,A4)')     '(A3,A',ISURFTYPE_LEN,',A5)'
WRITE(YRECFM,YFMT) 'SN_',HSURFTYPE,'_TYPE'
YCOMMENT=' '
!
CALL WRITE_SURF(HPROGRAM,YRECFM,TPSNOW%SCHEME,IRESP,HCOMMENT=YCOMMENT)
!
!
!        2.bis Snow metamorphism
!              -----------------
WRITE(YFMT,'(A9)')     '(A9,A)'
WRITE(YRECFM,YFMT) 'SNOW_NTEL'
YCOMMENT=' '
!
CALL WRITE_SURF(HPROGRAM,YRECFM,LSNOW_NTEL,IRESP,HCOMMENT=YCOMMENT)



!-------------------------------------------------------------------------------
!
!*       3.    Number of layers
!              ----------------
! If we find that there is now snow in the first layer,
! the number of layer ILAYER 
! is set to 0 
!
ALLOCATE(ZWORK(SIZE(TPSNOW%WSNOW,1),IPATCH))
!
IF (TPSNOW%NLAYER>0) THEN
  DO JPATCH=1,SIZE(TPSNOW%WSNOW,3)
    ZWORK(:,JPATCH)=TPSNOW%WSNOW(:,1,JPATCH)
  END DO
  CALL DETECT_FIELD(HPROGRAM,ZWORK,GSNOW)
ELSE
  GSNOW = .FALSE.
END IF

IF (GSNOW) THEN
  ILAYER=TPSNOW%NLAYER
ELSE
  ILAYER=0
END IF

WRITE(YFMT,'(A5,I1,A4)')     '(A3,A',ISURFTYPE_LEN,',A2)'
WRITE(YRECFM,YFMT) 'SN_',HSURFTYPE,'_N'
!
YCOMMENT    = '(INTEGER)'
!
CALL WRITE_SURF(HPROGRAM,YRECFM,ILAYER,IRESP,HCOMMENT=YCOMMENT)
!
IF (.NOT. GSNOW) THEN
  DEALLOCATE(ZWORK)
  IF (LHOOK) CALL DR_HOOK('MODI_WRITESURF_GR_SNOW:WRITESURF_GR_SNOW',1,ZHOOK_HANDLE)
  RETURN
END IF

!------------------------------------------------------------------------------
!
!*       4.    Snow reservoir
!              --------------
!
DO JLAYER = 1,TPSNOW%NLAYER
!
   YNLAYER='I1.1'
   IF (JLAYER>9) YNLAYER='I2.2'
!
  IF (TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='EBA' .OR. TPSNOW%SCHEME=='3-L' &
   .OR. TPSNOW%SCHEME=='CRO') THEN 
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'WSNOW_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A10,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_WSNOW_',HSURFTYPE,JLAYER,' (kg/m2)'
!
    ZWORK=TPSNOW%WSNOW(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)
  END IF
!
!*       5.    Snow density
!              ------------
!
  IF (TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='EBA' .OR. TPSNOW%SCHEME=='3-L' &
   .OR. TPSNOW%SCHEME=='CRO') THEN 
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'RSNOW_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A10,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_RSNOW_',HSURFTYPE,JLAYER,' (kg/m2)'
!
    ZWORK=TPSNOW%RHO(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)
  END IF
!
!*       6.    Snow temperature
!              ----------------
!
  IF (TPSNOW%SCHEME=='1-L') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'TSNOW_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A10,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_TSNOW_',HSURFTYPE,JLAYER,' (kg/m2)'
!
    ZWORK=TPSNOW%T(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)
  END IF
!
!*       7.    Heat content
!              ------------
!
  IF (TPSNOW%SCHEME=='3-L' .OR. TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'HSNOW_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A10,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_HSNOW_',HSURFTYPE,JLAYER,' (kg/m2)'
!
    ZWORK=TPSNOW%HEAT(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)
  END IF
!
!*       8.    Snow Gran1
!              ------------
!
  IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A7,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SGRAN1_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A11,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_SGRAN1_',HSURFTYPE,JLAYER,' (-)'
!
    ZWORK=TPSNOW%GRAN1(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)
  END IF
!
!*       9.    Snow Gran2
!              ------------
!
  IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A7,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SGRAN2_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A11,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_SGRAN2_',HSURFTYPE,JLAYER,' (-)'
!
    ZWORK=TPSNOW%GRAN2(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)
  END IF
!
!*       9.    Historical parameter
!              -------------------
!
 IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A6,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SHIST_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A10,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_SHIST_',HSURFTYPE,JLAYER,' (-)'
!
    ZWORK=TPSNOW%HIST(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)

 END IF
!*       10.    Age parameter
!              -------------------
!
 IF (TPSNOW%SCHEME=='CRO') THEN
    WRITE(YFMT,'(A5,I1,A6)')     '(A5,A',ISURFTYPE_LEN,','//YNLAYER//')'
    WRITE(YRECFM,YFMT) 'SAGE_',HSURFTYPE,JLAYER
    WRITE(YFMT,'(A6,I1,A9)')     '(A9,A',ISURFTYPE_LEN,','//YNLAYER//',A8))'
    WRITE(YCOMMENT,YFMT) 'X_Y_SAGE_',HSURFTYPE,JLAYER,' (-)'
!
    ZWORK=TPSNOW%AGE(:,JLAYER,:)
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)

 END IF

  
!
!-------------------------------------------------------------------------------
!
END DO
!
DEALLOCATE(ZWORK)
!
!-------------------------------------------------------------------------------
!
!*       8.    Albedo
!              ------
!
IF (TPSNOW%SCHEME=='D95' .OR. TPSNOW%SCHEME=='EBA' .OR. TPSNOW%SCHEME=='1-L' .OR. TPSNOW%SCHEME=='3-L' &
 .OR. TPSNOW%SCHEME=='CRO') THEN 
    WRITE(YFMT,'(A5,I1,A1)')     '(A6,A',ISURFTYPE_LEN,')'
    WRITE(YRECFM,YFMT) 'ASNOW_',HSURFTYPE
    WRITE(YFMT,'(A6,I1,A5)')     '(A10,A',ISURFTYPE_LEN,',A10)'
    WRITE(YCOMMENT,YFMT) 'X_Y_ASNOW_',HSURFTYPE,' (no unit)'
!
    CALL WRITE_SURF(HPROGRAM,YRECFM,TPSNOW%ALB(:,:),IRESP,HCOMMENT=YCOMMENT)
END IF
IF (LHOOK) CALL DR_HOOK('MODI_WRITESURF_GR_SNOW:WRITESURF_GR_SNOW',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITESURF_GR_SNOW
