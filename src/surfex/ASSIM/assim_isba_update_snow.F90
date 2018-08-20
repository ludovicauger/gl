!SFX_LIC Copyright 1994-2014 CNRS, Meteo-France and Universite Paul Sabatier
!SFX_LIC This is part of the SURFEX software governed by the CeCILL-C licence
!SFX_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt  
!SFX_LIC for details. version 1.
SUBROUTINE ASSIM_ISBA_UPDATE_SNOW (IO, NP, NPE, HPROGRAM, KI, PSWE, HTEST )

! ------------------------------------------------------------------------------------------
!  *****************************************************************************************
!
!  Routine to update snow field for ISBA
!  Trygve Aspelien, Separating IO  06/2013
!
!
! ******************************************************************************************
! ------------------------------------------------------------------------------------------
!
USE MODD_ISBA_OPTIONS_n, ONLY : ISBA_OPTIONS_t
USE MODD_ISBA_n, ONLY : ISBA_NPE_t, ISBA_NP_t, ISBA_PE_t, ISBA_P_t
!
USE MODD_CSTS,        ONLY : XTT
USE MODD_ASSIM,       ONLY : LSWE
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_SNOW_PAR,    ONLY : XANSMIN, XANSMAX, XRHOSMIN, XRHOSMAX
!
!
USE MODI_ABOR1_SFX
!
USE YOMHOOK,          ONLY : LHOOK,DR_HOOK
USE PARKIND1,         ONLY : JPRB
!
IMPLICIT NONE
!
TYPE(ISBA_OPTIONS_t), INTENT(INOUT) :: IO
TYPE(ISBA_NP_t), INTENT(INOUT) :: NP
TYPE(ISBA_NPE_t), INTENT(INOUT) :: NPE
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM  ! program calling surf. schemes
INTEGER,             INTENT(IN)    :: KI
REAL, DIMENSION(KI), INTENT(IN)    :: PSWE
CHARACTER(LEN=2),    INTENT(IN)    :: HTEST     ! must be equal to 'OK'
!
!    Declarations of local variables
!
TYPE(ISBA_P_t), POINTER :: PK
TYPE(ISBA_PE_t), POINTER :: PEK
!
REAL, DIMENSION(KI) :: ZSWE      ! Patch value of updated snow
REAL, DIMENSION(KI) :: ZSWE_ORIG ! Patch value of 1. guess
REAL, DIMENSION(KI) :: ZSWEGP    ! Grid point average of 1. guess 
REAL, DIMENSION(KI) :: ZSWEINC
REAL, DIMENSION(KI) :: ZSWE_IN
REAL, DIMENSION(KI) :: ZTS
!    Addtional snow fields with D95 snow scheme 
REAL, DIMENSION(KI) :: ZSNR     ! Snow density 
REAL, DIMENSION(KI) :: ZSNA     ! Snow albedo 
INTEGER  :: JL,JP,JI,JII,IMASK
REAL :: ZSWEMIN,ZSWEMAX,ZSWEMEAN,ZINCMIN,ZINCMAX,ZINCMEAN
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
! ----------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_UPDATE_SNOW',0,ZHOOK_HANDLE)
!
IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('ASSIM_ISBA_n: FATAL ERROR DURING ARGUMENT TRANSFER')
END IF
!
IF ( NPE%AL(1)%TSNOW%SCHEME=='D95' ) THEN
  JL = 1
ELSE
  CALL ABOR1_SFX("Update of snow is only implemented for D95")
ENDIF


!
! 1. guess grid average of SWE

ZSWEGP(:) = NPE%AL(1)%TSNOW%WSNOW(:,JL)

IF ( IO%NPATCH == 2 ) THEN
  WHERE (NPE%AL(2)%TSNOW%WSNOW(:,JL)/=XUNDEF)
     ZSWEGP(:) = NPE%AL(1)%TSNOW%WSNOW(:,JL)*NP%AL(1)%XPATCH(:)+NPE%AL(2)%TSNOW%WSNOW(:,JL)*NP%AL(2)%XPATCH(:)
     !ZSWEGP(:) = SUM(NPE%AL(:)%TSNOW%WSNOW(:,JL)*NP%AL(:)%XPATCH(:))
  ENDWHERE
ELSEIF ( IO%NPATCH > 2 ) THEN
  CALL ABOR1_SFX("Grid point guess of SWE not implemented for more than 2 patches")
ENDIF

! Loop patches
DO JP=1,IO%NPATCH

  PEK => NPE%AL(JP)

  ZSWE=0
  ZTS=XUNDEF

  IF ( LSWE ) THEN
     ZSWE_IN(:)=PSWE(:)
  ELSE
   ! Convert PSWE from meter to SWE
    WHERE( PEK%TSNOW%RHO(:,JL) /= XUNDEF )
      ZSWE_IN(:)=PSWE(:)*PEK%TSNOW%RHO(:,JL)
    ELSEWHERE
      ZSWE_IN(:)=PSWE(:) * ( 0.5 * ( XRHOSMIN + XRHOSMAX ))
    ENDWHERE
  ENDIF

  ! Only modified snow on patch if it is defined
  WHERE ( PEK%TSNOW%WSNOW(:,JL) /= XUNDEF )
    ZTS(:)=PEK%XTG(:,1)
    ZSWE_ORIG(:)=PEK%TSNOW%WSNOW(:,JL)

    ! Analysed values weighted to keep the ratio of snow at different patches
    ! constant
    WHERE ( ZSWEGP(:) > 1.0E-10)
       ZSWE(:) = ZSWE_IN(:)*ZSWE_ORIG(:)/ZSWEGP(:)
    ELSE WHERE
       ZSWE(:) = ZSWE_IN(:)     ! If snow analysis gives initial snow, 
                               ! then same amount on all patches
    END WHERE
    ! Set snow=0 where 1. guess = 0 and Ts>0, to avoid that the snow analysis introduce snow where it is no snow.
    WHERE ( ZSWE_ORIG(:)<1.0E-10 .AND. ZTS(:)>XTT )
       ZSWE(:)   = 0.0
    END WHERE

    ! Snow albedo and density are given initial values in points  
    ! which get initial snow in the snow analysis 
    ZSNA(:)=PEK%TSNOW%ALB(:)
    ZSNR(:)=PEK%TSNOW%RHO(:,JL)
    WHERE ( ZSWE_ORIG(:) < 1.0E-10 .AND. ZSWE(:)>= 1.0E-10 )
      ZSNA(:)    = 0.5 * ( XANSMIN + XANSMAX )
      ZSNR(:)    = 0.5 * ( XRHOSMIN + XRHOSMAX )
    END WHERE
    PEK%TSNOW%ALB(:)=ZSNA(:)
    PEK%TSNOW%RHO(:,JL)=ZSNR(:)
    PEK%TSNOW%WSNOW(:,JL)=ZSWE(:)
  END WHERE

  ! Calculate max, min mean of ZSWE and increments
  ZSWEMIN = 10000.
  ZSWEMAX = 0.
  ZSWEMEAN = 0.
  ZINCMIN = 10000.
  ZINCMAX = 0.
  ZINCMEAN = 0.
  ZSWEINC  = 0.
  JI       = 0
  DO JII = 1,KI
    IF ( PEK%TSNOW%WSNOW(JII,JL) /= XUNDEF ) THEN
      JI = JI + 1
      IF ( PEK%TSNOW%WSNOW(JII,JL) < ZSWEMIN  ) ZSWEMIN = PEK%TSNOW%WSNOW(JII,JL)
      IF ( PEK%TSNOW%WSNOW(JII,JL) > ZSWEMAX  ) ZSWEMAX = PEK%TSNOW%WSNOW(JII,JL)
      ZSWEMEAN = ZSWEMEAN + PEK%TSNOW%WSNOW(JII,JL)
      ZSWEINC(JII) = PEK%TSNOW%WSNOW(JII,JL) - ZSWE_ORIG(JII)
      IF ( ZSWEINC(JII) < ZINCMIN  ) ZINCMIN = ZSWEINC(JII)
      IF ( ZSWEINC(JII) > ZINCMAX  ) ZINCMAX = ZSWEINC(JII)
      ZINCMEAN = ZINCMEAN + ZSWEINC(JII)
    ENDIF
  ENDDO
  IF ( JI > 0 ) THEN
    ZSWEMEAN = ZSWEMEAN/JI
    ZINCMEAN = ZINCMEAN/JI
  ENDIF
  WRITE(*,*) 'Snow analysis update - patch/points:', JP,JI
  WRITE(*,'("  SURFRESERV.NEIGE - min, mean, max: ",3E13.4,I10)') ZSWEMIN,ZSWEMEAN,ZSWEMAX
  WRITE(*,'("  SNOW ana inc     - min, mean, max: ",3E13.4,I10)') ZINCMIN,ZINCMEAN,ZINCMAX

ENDDO

!
! -------------------------------------------------------------------------------------
 IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_UPDATE_SNOW',1,ZHOOK_HANDLE)
 END SUBROUTINE ASSIM_ISBA_UPDATE_SNOW

