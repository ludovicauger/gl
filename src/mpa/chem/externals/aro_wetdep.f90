
SUBROUTINE ARO_WETDEP(KLON,KLEV,NSV,KRR,PTSTEP   &
       ,PSVT        & !I [moments/molec_{air}] Transported moments of dust
       ,PZZ         & !I [m] height of layers
       ,PPABST      & ! Pressure
       ,PTHT        & ! Potential temperature
       ,PRHODREF    & !I [kg/m3] density of air
       ,KTCOUNT     & ! number of time step
       ,PRT         & ! moist field
       ,PEVAP       & ! evaporation profile
       ,KSPLITR     & ! rain sedimentation time splitting
       )



!
!*** *ARO_RAINAERO*
!
!    PURPOSE
!    -------

!     Interface routine for aerosol scavenging
  
!     AUTHOR.
!     -------
!      P. Tulet
!      10-03-08

!    MODIFICATIONS
!    -------------
!    01-02-2011 M. Mokhtari : Adaptation of ARO_RAINAERO under ARO_WETDEP for Aladin
!
!    EXTERNAL
!     -------



USE MODI_AER_WET_DEP
USE MODD_DUST
USE MODD_CSTS_DUST
USE MODD_CST
USE MODD_NSV, ONLY : NSV_DSTBEG, NSV_DSTEND, &
                     NSV_DSTDEPBEG, NSV_DSTDEPEND
USE MODE_DUST_PSD

 IMPLICIT NONE
 
!INPUT
INTEGER,   INTENT(IN)   :: KLON     ! NPROMA under CPG
INTEGER,   INTENT(IN)   :: KLEV     ! Number of vertical levels
INTEGER,   INTENT(IN)   :: NSV      ! Number of passive scalar
INTEGER,   INTENT(IN)   :: KRR      ! Number of moist variables
REAL,      INTENT(IN)   :: PTSTEP   ! Time step

REAL, DIMENSION(KLON,1,KLEV+2,NSV),INTENT(INOUT) :: PSVT 
REAL, DIMENSION(KLON,1,KLEV+2,KRR), INTENT(IN)   :: PRT   ! Moist variables at time t
             !I [moments/molec_{air}] transported moments of dust
REAL, DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PZZ        !I [m] height of layers
REAL, DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PRHODREF   !I [kg/m3] density of air
REAL, DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PTHT       !I [K] potentiel temperature
REAL, DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PPABST     !I [Pa] pressure
REAL, DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PEVAP      !I Evaporation
INTEGER, INTENT(IN)        :: KTCOUNT    ! Number of time step
INTEGER, INTENT(IN)        :: KSPLITR    ! Rain sedimentation time spliting
   
INTEGER :: JLEV,JK,JK1, IMODEIDX
INTEGER :: II, IKE, JSV
REAL    :: ZSIGMIN
REAL, DIMENSION(:,:,:,:), ALLOCATABLE :: ZRGDST,ZSIGDST,ZSVDST,ZNDST, ZVMASSMIN
REAL, DIMENSION(:),       ALLOCATABLE  :: ZMASSMIN, ZINIRADIUS


!--------------------------------------------------------------------


! 1) Initialization of aerosols acqueous variables

IF (KTCOUNT == 1) THEN
  PSVT(:,:,:,NSV_DSTDEPBEG:NSV_DSTDEPEND) =  0.
END IF


ALLOCATE(ZSIGDST(SIZE(PSVT,1),SIZE(PSVT,2),SIZE(PSVT,3),NMODE_DST))
ALLOCATE(ZRGDST(SIZE(PSVT,1),SIZE(PSVT,2),SIZE(PSVT,3),NMODE_DST))  
ALLOCATE(ZSVDST(SIZE(PSVT,1),SIZE(PSVT,2),SIZE(PSVT,3),NMODE_DST*3))
ALLOCATE(ZNDST(SIZE(PSVT,1),SIZE(PSVT,2),SIZE(PSVT,3),NMODE_DST))
ALLOCATE(ZMASSMIN(NMODE_DST))
ALLOCATE(ZINIRADIUS(NMODE_DST))
ALLOCATE(ZVMASSMIN(SIZE(PSVT,1),SIZE(PSVT,2),SIZE(PSVT,3),NMODE_DST))
!

ZSVDST(:,:,:,:) = 0.

!     3.1 Minimum mass to transfer between dry mass or in-cloud droplets

DO JSV=1,NMODE_DST
  IMODEIDX = JPDUSTORDER(JSV)
   IF (CRGUNITD=="MASS") THEN
    ZINIRADIUS(JSV) = XINIRADIUS(IMODEIDX) * EXP(-3.*(LOG(XINISIG(IMODEIDX)))**2)
   ELSE
    ZINIRADIUS(JSV) = XINIRADIUS(IMODEIDX)
   END IF
   IF (LVARSIG) THEN
    ZSIGMIN = XSIGMIN
   ELSE
    ZSIGMIN = XINISIG(IMODEIDX)
   ENDIF
   ZMASSMIN(JSV) = XN0MIN(IMODEIDX) * (ZINIRADIUS(JSV)**3)*EXP(4.5 * LOG(ZSIGMIN)**2)
! volume/um3 =>  #/molec_{air}
   ZVMASSMIN(:,:,:,JSV)=  ZMASSMIN(JSV) * XMD * XPI * 4./3. * XDENSITY_DUST  / &
                 (XMOLARWEIGHT_DUST*XM3TOUM3*PRHODREF(:,:,:))
ENDDO
  
!
!     3.3 Compute and store Standard deviation and mean radius 
!         from moments
  CALL PPP2DUST(PSVT(:,:,:,NSV_DSTBEG:NSV_DSTEND), &
                PRHODREF(:,:,:),                   &
                ZSIGDST(:,:,:,:),                  &
                ZRGDST(:,:,:,:),                   &
                ZNDST(:,:,:,:))

!     3.4 Compute acquous aerosol mass vector from moment scalar vector
!
  DO JSV= 1, NMODE_DST
   IF (LVARSIG) THEN
    ZSVDST(:,:,:,JSV) = PSVT(:,:,:,NSV_DSTBEG+1+(JSV-1)*3)
   ELSE IF (LRGFIX_DST) THEN
    ZSVDST(:,:,:,JSV) = PSVT(:,:,:,NSV_DSTBEG+JSV-1)
   ELSE
    ZSVDST(:,:,:,JSV) = PSVT(:,:,:,NSV_DSTBEG+1+(JSV-1)*2)
   ENDIF
  ENDDO    
  DO JSV=1,2*NMODE_DST
    ZSVDST(:,:,:,NMODE_DST+JSV) = PSVT(:,:,:,NSV_DSTDEPBEG-1+JSV)
  ENDDO

! One moment cloud scheme
  CALL AER_WET_DEP           (KSPLITR,          &
                              PTSTEP,           &
                              PZZ(:,:,:),       &
                              PRHODREF(:,:,:),  &
                              PRT(:,:,:,2),     &
                              PRT(:,:,:,3),     &
                              PRT(:,:,:,2),     &
                              PRT(:,:,:,3),     &
                              ZSVDST(:,:,:,:),  &
                              PTHT(:,:,:),      &
                              PPABST(:,:,:),    &
                              ZRGDST(:,:,:,:),  &
                              PEVAP(:,:,:),     &
                              NMODE_DST,        &
                              XDENSITY_DUST,    &
                              ZVMASSMIN         )

!      Compute return to moment vector

  DO JSV=1,NMODE_DST
   IF (LVARSIG) THEN
    PSVT(:,:,:,NSV_DSTBEG+1+(JSV-1)*3) = ZSVDST(:,:,:,JSV)
   ELSE IF (LRGFIX_DST) THEN
    PSVT(:,:,:,NSV_DSTBEG+JSV-1) = ZSVDST(:,:,:,JSV)
   ELSE
    PSVT(:,:,:,NSV_DSTBEG+1+(JSV-1)*2) = ZSVDST(:,:,:,JSV)
   ENDIF
  ENDDO    
                             
!      Return to lognormal distribution (compute M0 and M6 using RG, SIG and
!     new mass from M3)

  CALL DUST2PPP(PSVT(:,:,:,NSV_DSTBEG:NSV_DSTEND), &
                PRHODREF(:,:,:),                   &
                ZSIGDST(:,:,:,:),                  &
                ZRGDST(:,:,:,:))

  DO JSV=1,2*NMODE_DST
     PSVT(:,:,:,NSV_DSTDEPBEG-1+JSV) =  ZSVDST(:,:,:,NMODE_DST+JSV) 
  ENDDO

!DO JSV=1,2*NMODE_DST
!print*,'JSV=',JSV,'****',&
!'PSVT-DEP=', MINVAL(PSVT(:,:,:,NSV_DSTDEPBEG-1+JSV)),MAXVAL(PSVT(:,:,:,NSV_DSTDEPBEG-1+JSV))
!ENDDO

  DEALLOCATE(ZSIGDST)
  DEALLOCATE(ZRGDST)  
  DEALLOCATE(ZSVDST)
  DEALLOCATE(ZNDST)
  DEALLOCATE(ZMASSMIN)
  DEALLOCATE(ZINIRADIUS)
  DEALLOCATE(ZVMASSMIN)

END SUBROUTINE ARO_WETDEP

