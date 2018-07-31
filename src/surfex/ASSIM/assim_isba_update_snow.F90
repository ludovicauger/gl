SUBROUTINE ASSIM_ISBA_UPDATE_SNOW(YPROGRAM, KI, PSWE, HTEST )

! ------------------------------------------------------------------------------------------
!  *****************************************************************************************
!
!  Routine to update snow field for ISBA
!  Trygve Aspelien, Separating IO  06/2013
!
!
! ******************************************************************************************
! ------------------------------------------------------------------------------------------
USE MODN_IO_OFFLINE,  ONLY : CPREPFILE
USE YOMHOOK,          ONLY : LHOOK,DR_HOOK
USE PARKIND1,         ONLY : JPRB
USE MODD_CSTS,        ONLY : XTT
USE MODD_ISBA_n,      ONLY : XTG,TSNOW,NPATCH,XPATCH
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_SNOW_PAR,    ONLY : XANSMIN, XANSMAX, XRHOSMIN, XRHOSMAX

USE MODI_ABOR1_SFX


IMPLICIT NONE
CHARACTER(LEN=6),    INTENT(IN)    :: YPROGRAM  ! program calling surf. schemes
INTEGER,             INTENT(IN)    :: KI
REAL, DIMENSION(KI), INTENT(IN)    :: PSWE
CHARACTER(LEN=2),    INTENT(IN)    :: HTEST     ! must be equal to 'OK'
!
!    Declarations of local variables
!
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE
INTEGER                           :: NLAYER,JPATCH
REAL, DIMENSION(KI)               :: ZSWE      ! Patch value of updated snow
REAL, DIMENSION(KI)               :: ZSWE_ORIG ! Patch value of 1. guess
REAL, DIMENSION(KI)               :: ZSWEGP    ! Grid point average of 1. guess 
REAL, DIMENSION(KI)               :: ZSWEINC
REAL, DIMENSION(KI)               :: ZTS
!    Addtional snow fields with D95 snow scheme 
REAL, DIMENSION(KI)               :: ZSNR     ! Snow density 
REAL, DIMENSION(KI)               :: ZSNA     ! Snow albedo 
!
INTEGER                           :: II, JI
REAL                              :: ZSWEMAX, ZSWEMIN, ZSWEMEAN
REAL                              :: ZINCMAX, ZINCMIN, ZINCMEAN
!
! ----------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_UPDATE_SNOW',0,ZHOOK_HANDLE)
 
IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('ASSIM_ISBA_n: FATAL ERROR DURING ARGUMENT TRANSFER')
END IF

IF ( TSNOW%SCHEME=='D95' ) THEN
  NLAYER=1
ELSE
  CALL ABOR1_SFX("Update of snow is only implemented for D95")
ENDIF

! 1. guess grid average of SWE

! WRITE(*,*) "TSNOW%WSNOW(:,NLAYER,:):", TSNOW%WSNOW(:,NLAYER,:)
! WRITE(*,*) "XPATCH(:,:):            ", XPATCH(:,:)
ZSWEGP(:) = TSNOW%WSNOW(:,NLAYER,1)

IF ( NPATCH == 2 ) THEN
  WHERE (TSNOW%WSNOW(:,NLAYER,2)/=XUNDEF)
     ZSWEGP(:) = SUM(TSNOW%WSNOW(:,NLAYER,:)*XPATCH(:,:), DIM=2)
  ENDWHERE
ELSEIF ( NPATCH > 2 ) THEN
  CALL ABOR1_SFX("Grid point guess of SWE not implemented for more than 2 patches")
ENDIF

! Loop patches
DO JPATCH=1,NPATCH

  ! Only modified snow on patch if it is defined
  WHERE ( TSNOW%WSNOW(:,NLAYER,JPATCH) /= XUNDEF )
    ZTS(:)=XTG(:,1,JPATCH)
    ZSWE_ORIG(:)=TSNOW%WSNOW(:,NLAYER,JPATCH)

    ! Analysed values weighted to keep the ratio of snow at different patches
    ! constant
    WHERE ( ZSWEGP(:) > 1.0E-10)
       ZSWE(:) = PSWE(:)*ZSWE_ORIG(:)/ZSWEGP(:)
    ELSE WHERE
       ZSWE(:)   = PSWE(:)     ! If snow analysis gives initial snow, 
                               ! then same amount on all patches
    END WHERE
    ! Set snow=0 where 1. guess = 0 and Ts>0, to avoid that the snow analysis introduce snow where it is no snow.
    WHERE ( ZSWE_ORIG(:)<1.0E-10 .AND. ZTS(:)>XTT )
       ZSWE(:)   = 0.0
    END WHERE

    ! Snow albedo and density are given initial values in points  
    ! which get initial snow in the snow analysis 
    ZSNA(:)=TSNOW%ALB(:,JPATCH)
    ZSNR(:)=TSNOW%RHO(:,NLAYER,JPATCH)
    WHERE ( ZSWE_ORIG(:) < 1.0E-10 .AND. ZSWE(:)>= 1.0E-10 ) 
      ZSNA(:)    = 0.5 * ( XANSMIN + XANSMAX ) 
      ZSNR(:)    = 0.5 * ( XRHOSMIN + XRHOSMAX ) 
    END WHERE 
    TSNOW%ALB(:,JPATCH)=ZSNA(:)
    TSNOW%RHO(:,NLAYER,JPATCH)=ZSNR(:)
    TSNOW%WSNOW(:,NLAYER,JPATCH)=ZSWE(:)
  END WHERE

  ! Calculate max, min mean of ZSWE and increments
  ZSWEMIN = 10000.
  ZSWEMAX = 0.
  ZSWEMEAN = 0.
  ZINCMIN = 10000.
  ZINCMAX = 0.
  ZINCMEAN = 0.
  JI       = 0
  DO II = 1,KI
    IF ( TSNOW%WSNOW(II,NLAYER,JPATCH) /= XUNDEF ) THEN
     JI = JI + 1
     IF ( ZSWE(II) < ZSWEMIN  ) ZSWEMIN = ZSWE(II) 
     IF ( ZSWE(II) > ZSWEMAX  ) ZSWEMAX = ZSWE(II)
     ZSWEMEAN = ZSWEMEAN + ZSWE(II)
     ZSWEINC(II) = ZSWE(II) - ZSWE_ORIG(II)
     IF ( ZSWEINC(II) < ZINCMIN  ) ZINCMIN = ZSWEINC(II)
     IF ( ZSWEINC(II) > ZINCMAX  ) ZINCMAX = ZSWEINC(II)
     ZINCMEAN = ZINCMEAN + ZSWEINC(II)
    ENDIF
  ENDDO
  IF ( JI > 0 ) THEN
    ZSWEMEAN = ZSWEMEAN/JI
    ZINCMEAN = ZINCMEAN/JI
  ENDIF
  WRITE(*,*) 'Snow analysis update - patch/points:', JPATCH,JI
  WRITE(*,'("  SURFRESERV.NEIGE - min, mean, max: ",3E13.4,I10)') ZSWEMIN,ZSWEMEAN,ZSWEMAX
  WRITE(*,'("  SNOW ana inc     - min, mean, max: ",3E13.4,I10)') ZINCMIN,ZINCMEAN,ZINCMAX

ENDDO
!
! -------------------------------------------------------------------------------------
 IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_UPDATE_SNOW',1,ZHOOK_HANDLE)
 END SUBROUTINE ASSIM_ISBA_UPDATE_SNOW
