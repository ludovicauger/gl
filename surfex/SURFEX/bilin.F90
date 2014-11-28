SUBROUTINE BILIN (KLUOUT,PX1,PY1,PFIELD1,PX2,PY2,PFIELD2,OINTERP)

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE
INTEGER,              INTENT(IN)  :: KLUOUT  
REAL, DIMENSION(:),   INTENT(IN)  :: PX1     
REAL, DIMENSION(:),   INTENT(IN)  :: PY1     
REAL, DIMENSION(:,:), INTENT(IN)  :: PFIELD1 
REAL, DIMENSION(:),   INTENT(IN)  :: PX2     
REAL, DIMENSION(:),   INTENT(IN)  :: PY2     
REAL, DIMENSION(:),   INTENT(OUT) :: PFIELD2 
LOGICAL, DIMENSION(:),INTENT(IN)  :: OINTERP 

!CALL SFXINT4 (KLUOUT,PX1,PY1,PFIELD1,PX2,PY2,PFIELD2,OINTERP)
CALL SFXBILIN (KLUOUT,PX1,PY1,PFIELD1,PX2,PY2,PFIELD2,OINTERP)

CONTAINS

SUBROUTINE SFXINT4 (KLUOUT, PX1, PY1, PF1, PX2, PY2, PF2, LDINTERP)

USE PARKIND1, ONLY : JPIM, JPRB
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODI_HOR_EXTRAPOL_SURF

IMPLICIT NONE


INTEGER (KIND=JPIM), INTENT (IN) :: KLUOUT
REAL (KIND=JPRB), INTENT (IN)    :: PX1 (:)
REAL (KIND=JPRB), INTENT (IN)    :: PY1 (:)
REAL (KIND=JPRB), INTENT (IN)    :: PF1 (:,:)
REAL (KIND=JPRB), INTENT (IN)    :: PX2 (:)
REAL (KIND=JPRB), INTENT (IN)    :: PY2 (:)
REAL (KIND=JPRB), INTENT (OUT)   :: PF2 (:)
LOGICAL,          INTENT (IN)    :: LDINTERP (:)

REAL (KIND=JPRB), PARAMETER :: ZEPSIL = 1.E-5_JPRB
REAL (KIND=JPRB) :: ZWLSI1, ZWLSI2, ZWLSI3, ZWLSI4, ZWLSI5, ZWLSI6, &
                  & ZWLSI7, ZWLSI8, ZWLSI9, ZWLSI10, ZWLSI11, ZWLSI12, &
                  & ZWLSI13, ZWLSI14, ZWLSI15, ZWLSI16, ZWLSI17
REAL (KIND=JPRB) :: ZDY, ZWY, ZCY, ZWXN, ZCXN, ZWXS, ZCXS
INTEGER (KIND=JPIM) :: IMKIN1, IMKIN2, IMKIN3, IMKIN4, IMKOUT
REAL (KIND=JPRB) :: PDLO (2, 1), PDLAT (1), PDELY, ZSUM
REAL (KIND=JPRB) :: ZLON, ZLAT
INTEGER (KIND=JPIM) :: J, J2
INTEGER (KIND=JPIM) :: IIN, JI, JJ
REAL (KIND=JPRB) :: ZX1 (SIZE (PF1)), ZY1 (SIZE (PF1)), ZF1 (SIZE (PF1))
INTEGER (KIND=JPIM) :: KX1, KY1, KLEN2
REAL (KIND=JPRB), ALLOCATABLE, SAVE :: PWXX (:,:)
INTEGER (KIND=JPIM), ALLOCATABLE, SAVE :: IX1 (:,:), IY1 (:,:)
REAL (KIND=JPRB), ALLOCATABLE, SAVE :: PX1_SAVE (:), PY1_SAVE (:)
REAL (KIND=JPRB), ALLOCATABLE, SAVE :: PX2_SAVE (:), PY2_SAVE (:)
LOGICAL, ALLOCATABLE, SAVE :: LLMASK_SAVE (:,:)
LOGICAL :: LLCOMP, LLSAME
REAL (KIND=JPRB) :: PDELX, ZDLO_1, ZDLAT1
INTEGER (KIND=JPIM) :: ILO, ILA, ILAG
REAL (KIND=JPRB) :: ZYIN

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('SFXINT4',0,ZHOOK_HANDLE)

KX1 = SIZE (PX1)
KY1 = SIZE (PY1)
KLEN2 = SIZE (PF2)

LLSAME = ALLOCATED (PWXX)

IF (LLSAME) THEN
  LLSAME =       (SIZE (PX1_SAVE) == SIZE (PX1) .AND. &
                & SIZE (PY1_SAVE) == SIZE (PY1) .AND. &
                & SIZE (PX2_SAVE) == SIZE (PX2) .AND. &
                & SIZE (PY2_SAVE) == SIZE (PY2))
  IF (LLSAME) THEN
    LLSAME =       (ALL (PX1_SAVE == PX1) .AND. &
                  & ALL (PY1_SAVE == PY1) .AND. &
                  & ALL (PX2_SAVE == PX2) .AND. &
                  & ALL (PY2_SAVE == PY2) .AND. &
                  & ALL (LLMASK_SAVE .EQV. (PF1 (:,:) /= XUNDEF)))
  ENDIF
ENDIF

IF (LLSAME) WRITE (KLUOUT, *) "Match !"

LLCOMP = .NOT. LLSAME

IF (LLCOMP) THEN
  IF (ALLOCATED (PWXX)) THEN
    DEALLOCATE (PWXX, IX1, IY1, PX1_SAVE, PY1_SAVE, PX2_SAVE, PY2_SAVE, LLMASK_SAVE)
  ENDIF
  ALLOCATE (PWXX (KLEN2,4), IX1 (KLEN2, 4), IY1 (KLEN2, 4))
  ALLOCATE (PX1_SAVE (KX1), PY1_SAVE (KY1), PX2_SAVE (KLEN2), PY2_SAVE (KLEN2), LLMASK_SAVE (KX1, KY1))
  PX1_SAVE = PX1
  PY1_SAVE = PY1
  PX2_SAVE = PX2
  PY2_SAVE = PY2
  LLMASK_SAVE = PF1 (:,:) /= XUNDEF
ENDIF


DO J2 = 1, KLEN2

  IF (LLCOMP) THEN

    DO J = 1, KX1 
      IF ((PX1 (J) <= PX2 (J2)) .AND. (PX2 (J2) <= PX1 (J+1))) THEN
        IX1 (J2,1) = J 
        IX1 (J2,2) = J + 1 
        IX1 (J2,3) = J 
        IX1 (J2,4) = J + 1 
        EXIT
      ENDIF
    ENDDO
   
    DO J = 1, KY1 
      IF ((PY1 (J) <= PY2 (J2)) .AND. (PY2 (J2) <= PY1 (J+1))) THEN
        IY1 (J2,1) = J + 1 
        IY1 (J2,2) = J + 1 
        IY1 (J2,3) = J 
        IY1 (J2,4) = J 
        EXIT
      ENDIF
    ENDDO
   

    ZLON = (PX2 (J2) - PX1 (IX1 (J2,1))) / (PX1 (IX1 (J2,1)+1) - PX1 (IX1 (J2,1)))
    ZLAT = (PY2 (J2) - PY1 (IY1 (J2,3))) / (PY1 (IY1 (J2,3)+1) - PX1 (IY1 (J2,3)))
    
    PDLO (1, 1) = ZLON
    PDLO (2, 1) = ZLON
    PDLAT (1) = 1._JPRB - ZLAT
    PDELY = 1._JPRB

#ifdef UNDEF
    PDELX = PX1 (2) - PX1 (1)
    PDELY = PY1 (2) - PY1 (1)

    ILO = INT (PX2 (J2)/PDELX)+1
    ZDLO_1=PX2 (J2)/PDELX+ 1.0_JPRB-REAL(ILO,JPRB)
    PDLO (1, 1) = ZDLO_1
    PDLO (2, 1) = ZDLO_1

    ILAG = INT (PY2 (J2) / PDELY) + 1
    ILA = ILAG
    ZYIN = PDELY * REAL (ILA)
    ZDLAT1=PY2(J2)-ZYIN
    PDLAT (1) = ZDLAT1
#endif
    
   
    ZWLSI1=1._JPRB
    ZWLSI2=1._JPRB
    ZWLSI3=1._JPRB
    ZWLSI4=1._JPRB
    
    ZWLSI14=0._JPRB
    ZWLSI15=0._JPRB
    ZWLSI17=0._JPRB
    
    IMKOUT = 1
    IMKIN1 = 0
    IMKIN2 = 0
    IMKIN3 = 0
    IMKIN4 = 0
   
    IF (PF1 (IX1 (J2,1), IY1 (J2,1)) /= XUNDEF) IMKIN1 = 1
    IF (PF1 (IX1 (J2,2), IY1 (J2,2)) /= XUNDEF) IMKIN2 = 1
    IF (PF1 (IX1 (J2,3), IY1 (J2,3)) /= XUNDEF) IMKIN3 = 1
    IF (PF1 (IX1 (J2,4), IY1 (J2,4)) /= XUNDEF) IMKIN4 = 1
   
    IF(IMKIN1 /= IMKOUT) ZWLSI1=0.0_JPRB
    IF(IMKIN2 /= IMKOUT) ZWLSI2=0.0_JPRB
    IF(IMKIN3 /= IMKOUT) ZWLSI3=0.0_JPRB
    IF(IMKIN4 /= IMKOUT) ZWLSI4=0.0_JPRB
    
    ZWLSI14=MIN(ZWLSI1+ZWLSI2,1.0_JPRB)
    ZWLSI15=MIN(ZWLSI3+ZWLSI4,1.0_JPRB)
    ZWLSI17=MIN(ZWLSI14+ZWLSI15,1.0_JPRB)
    
    ZWLSI1=1.0_JPRB-INT(ZWLSI14+ZEPSIL)*(1.0_JPRB-ZWLSI1)
    ZWLSI2=1.0_JPRB-INT(ZWLSI14+ZEPSIL)*(1.0_JPRB-ZWLSI2)
    ZWLSI3=1.0_JPRB-INT(ZWLSI15+ZEPSIL)*(1.0_JPRB-ZWLSI3)
    ZWLSI4=1.0_JPRB-INT(ZWLSI15+ZEPSIL)*(1.0_JPRB-ZWLSI4)
    
    ZWLSI14=1.0_JPRB-INT(ZWLSI17+ZEPSIL)*(1.0_JPRB-ZWLSI14)
    ZWLSI15=1.0_JPRB-INT(ZWLSI17+ZEPSIL)*(1.0_JPRB-ZWLSI15)
    
    ZDY=PDLAT(1)/PDELY
    ZWY=ZWLSI15*(1.0_JPRB+ZWLSI14*(ZDY-1.0_JPRB))
    ZCY=1.0_JPRB-ZWY
    
    ZWXN=ZWLSI2*(1.0_JPRB+ZWLSI1*(PDLO(1,1)-1.0_JPRB))
    ZCXN=1.0_JPRB-ZWXN
    
    ZWXS=ZWLSI4*(1.0_JPRB+ZWLSI3*(PDLO(2,1)-1.0_JPRB))
    ZCXS=1.0_JPRB-ZWXS
    
    PWXX(J2,1)  = ZCXN*ZCY
    PWXX(J2,2)  = ZWXN*ZCY
    PWXX(J2,3)  = ZCXS*ZWY
    PWXX(J2,4)  = ZWXS*ZWY
    
    
    IF(IMKIN1 /= IMKOUT) PWXX(J2,1)=0.0_JPRB
    IF(IMKIN2 /= IMKOUT) PWXX(J2,2)=0.0_JPRB
    IF(IMKIN3 /= IMKOUT) PWXX(J2,3)=0.0_JPRB
    IF(IMKIN4 /= IMKOUT) PWXX(J2,4)=0.0_JPRB

#ifdef UNDEF
    IF (J2 < 50) THEN
      WRITE (KLUOUT, '("PDLAT(1) = ",E20.10)') PDLAT(1)
      WRITE (KLUOUT, '("PDELY = ",E20.10)') PDELY
      WRITE (KLUOUT, '("PDLO(1,1) = ",E20.10)') PDLO(1,1)
      WRITE (KLUOUT, '("PDLO(2,1) = ",E20.10)') PDLO(2,1)
      WRITE (KLUOUT, '("ZDY = ",E20.10)') ZDY
      WRITE (KLUOUT, '("ZCY = ",E20.10)') ZCY
      WRITE (KLUOUT, '("ZWXN = ",E20.10)') ZWXN
      WRITE (KLUOUT, '("ZCXN = ",E20.10)') ZCXN
      WRITE (KLUOUT, '("ZWXS = ",E20.10)') ZWXS
      WRITE (KLUOUT, '("ZCXS = ",E20.10)') ZCXS
      WRITE (KLUOUT, '(E20.10," = ",E20.10," * ",E20.10)') PWXX(J2,1), ZCXN, ZCY
      WRITE (KLUOUT, '(E20.10," = ",E20.10," * ",E20.10)') PWXX(J2,2), ZWXN, ZCY
      WRITE (KLUOUT, '(E20.10," = ",E20.10," * ",E20.10)') PWXX(J2,3), ZCXS, ZWY
      WRITE (KLUOUT, '(E20.10," = ",E20.10," * ",E20.10)') PWXX(J2,4), ZWXS, ZWY
    ENDIF
#endif

    ZSUM = SUM (PWXX(J2,1:4))
    IF (ZSUM > 0._JPRB) THEN
      PWXX(J2,1:4) = PWXX(J2,1:4) / ZSUM
    ENDIF

  ENDIF


  IF (ALL (PWXX (J2,:) == 0)) THEN
    PF2 (J2) = XUNDEF
    CYCLE
  ENDIF

  PF2 (J2) = &
             & PWXX (J2,1) * PF1 (IX1 (J2,1), IY1 (J2,1)) + &
             & PWXX (J2,2) * PF1 (IX1 (J2,2), IY1 (J2,2)) + &
             & PWXX (J2,3) * PF1 (IX1 (J2,3), IY1 (J2,3)) + &
             & PWXX (J2,4) * PF1 (IX1 (J2,4), IY1 (J2,4))

#ifdef UNDEF
  IF (J2 < 50) THEN
    WRITE (KLUOUT, '(E20.10," = ",E20.10," * ",E20.10," + "E20.10," * ",E20.10," + ",&
                    &E20.10," * ",E20.10," + ",E20.10," * ",E20.10)') &
    PF2 (J2),  &
               & PWXX (J2,1), PF1 (IX1 (J2,1), IY1 (J2,1)), &
               & PWXX (J2,2), PF1 (IX1 (J2,2), IY1 (J2,2)), &
               & PWXX (J2,3), PF1 (IX1 (J2,3), IY1 (J2,3)), &
               & PWXX (J2,4), PF1 (IX1 (J2,4), IY1 (J2,4))
  ENDIF
#endif


ENDDO

IF (COUNT(PF2(:)==XUNDEF .AND. LDINTERP(:))==0) THEN
  IF (LHOOK) CALL DR_HOOK('BILIN',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (COUNT(PF1(:,:)/=XUNDEF)==0) THEN
  IF (LHOOK) CALL DR_HOOK('BILIN',1,ZHOOK_HANDLE)
  RETURN
ENDIF

WRITE(KLUOUT,*) ' Remaining horizontal extrapolations'
WRITE(KLUOUT,*) ' Total number of input data     : ',COUNT(PF1(:,:)/=XUNDEF)
WRITE(KLUOUT,*) ' Number of points to interpolate: ',COUNT(PF2(:)==XUNDEF .AND. LDINTERP(:))

IIN=0
DO JJ=1,KY1
  DO JI=1,KX1
    IIN = IIN +1
    ZX1    (IIN) = PX1    (JI)
    ZY1    (IIN) = PY1       (JJ)
    ZF1(IIN) = PF1(JI,JJ)
  END DO
END DO

CALL HOR_EXTRAPOL_SURF(KLUOUT,'XY  ',ZY1,ZX1,ZF1,PY2,PX2,PF2,LDINTERP)

IF (LHOOK) CALL DR_HOOK ('SFXINT4',1,ZHOOK_HANDLE)

END SUBROUTINE


!
!     #########
     SUBROUTINE SFXBILIN (KLUOUT,PX1,PY1,PFIELD1,PX2,PY2,PFIELD2,OINTERP)
!     #########################################################################
!
!!****  *BILINEAR * - subroutine to interpolate surface FIELD
!!
!!    PURPOSE
!!    -------
!!
!!
!!**  METHOD
!!    ------
!!
!!     Interpolation is bilinear, and uses 9 grid points, located in the
!!   center of model 1 grid mesh, and at the boundaries of this grid
!!   mesh (2 X limits, 2 Y limits and 4 corners).
!!     This implies that the grid mesh values located around the model 1
!!   grid mesh are not used directly. The values at the boundaries of the
!!   grid mesh are defined by the average between the middle point
!!   (this grid mesh value), and the one in the considered direction.
!!   So the eight grid meshes around the considered grid mesh are used
!!   equally.
!!     This is important to note that these average values are erased
!!   and replaced by zero if they are at the limit of any grid
!!   mesh with the zero value. This allows to insure zero value in model 2
!!   grid meshes where there was not the considered class in corresponding
!!   model 1 grid mesh, and to insure continuity of the FIELD type
!!   at such boundaries.
!!
!!
!!    The arrays and array index are defined on the following (model1) grid:
!!
!!
!!        XFIELD                    XFIELD                    XFIELD
!!          *                         *                         *
!!       i-1,j+1                    i,j+1                    i+1,j+1
!!
!!
!!
!!                   ZFIELD_XY     ZFIELD_Y    ZFIELD_XY
!!                       *            *            *
!!                     i,j+1        i,j+1       i+1,j+1
!!
!!
!!
!!        XFIELD      ZFIELD_X      XFIELD      ZFIELD_X      XFIELD
!!          *            *            *            *            *
!!        i-1,j         i,j          i,j         i+1,j        i+1,j
!!
!!
!!
!!                    ZFIELD_XY     ZFIELD_Y    ZFIELD_XY
!!                       *            *            *
!!                      i,j          i,j         i+1,j
!!
!!
!!
!!        XFIELD                    XFIELD                    XFIELD
!!          *                         *                         *
!!       i-1,j-1                    i,j-1                    i+1,j-1
!!
!!
!!
!!
!!
!!    AUTHOR
!!    ------
!!
!!       V. Masson     * METEO-FRANCE *
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      Original     01/2004
! TD&DD: added OpenMP directives

!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODI_HOR_EXTRAPOL_SURF
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of dummy arguments :
!
INTEGER,              INTENT(IN)  :: KLUOUT  ! output listing logical unit
REAL, DIMENSION(:),   INTENT(IN)  :: PX1     ! X coordinate of the regular input grid
REAL, DIMENSION(:),   INTENT(IN)  :: PY1     ! Y coordinate of the regular input grid
REAL, DIMENSION(:,:), INTENT(IN)  :: PFIELD1 ! FIELD on regular input grid
REAL, DIMENSION(:),   INTENT(IN)  :: PX2     ! X coordinate of all points of output grid
REAL, DIMENSION(:),   INTENT(IN)  :: PY2     ! Y coordinate of all points of output grid
REAL, DIMENSION(:),   INTENT(OUT) :: PFIELD2 ! FIELD on model 2
LOGICAL, DIMENSION(:),INTENT(IN)  :: OINTERP ! .true. where physical value is needed
!
!
!*       0.2    Declarations of local variables for print on FM file
!
! 
REAL, DIMENSION (:,:), ALLOCATABLE   :: ZW       ! weight. 1 if defined, 
                                                 !         0 if FIELD=XUNDEF
REAL, DIMENSION (:,:), ALLOCATABLE   :: ZW_FIELD ! weight. * FIELD
REAL, DIMENSION (:,:), ALLOCATABLE   :: ZFIELD_X ! FIELD at mesh interface
REAL, DIMENSION (:,:), ALLOCATABLE   :: ZFIELD_Y ! FIELD at mesh interface
REAL, DIMENSION (:,:), ALLOCATABLE   :: ZFIELD_XY! FIELD at mesh corner
REAL, DIMENSION (SIZE(PX1)+1)        :: ZX       ! X coordinate of left   limit of input meshes
REAL, DIMENSION (SIZE(PY1)+1)        :: ZY       ! Y coordinate of bottom limit of input meshes
REAL, DIMENSION (:),   ALLOCATABLE   :: ZX1      ! input X coordinate of all points
REAL, DIMENSION (:),   ALLOCATABLE   :: ZY1      ! input Y coordinate of all points
REAL, DIMENSION (:),   ALLOCATABLE   :: ZFIELD1  ! input field of all points
!
INTEGER, DIMENSION(SIZE(PFIELD2))    :: ICI, ICJ
REAL                                 :: ZC1_X    ! coefficient for left   points
REAL                                 :: ZC2_X    ! coefficient for middle points
REAL                                 :: ZC3_X    ! coefficient for right  points
REAL                                 :: ZC1_Y    ! coefficient for bottom points
REAL                                 :: ZC2_Y    ! coefficient for middle points
REAL                                 :: ZC3_Y    ! coefficient for top    points
!
INTEGER                              :: IIU       ! model 1 X size
INTEGER                              :: IJU       ! model 1 Y size
!
INTEGER                              :: JI        ! grid 1 x index
INTEGER                              :: JJ        ! grid 1 y index
INTEGER                              :: IIN       ! loop counter on all input points
!
INTEGER                              :: JL        ! grid 2 index
!
REAL                                 :: ZEPS=1.E-3
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('BILIN_1',0,ZHOOK_HANDLE)
IIU=SIZE(PFIELD1,1)
IJU=SIZE(PFIELD1,2)
!
!* weighting factor
!
ALLOCATE(ZW(IIU,IJU))
WHERE (PFIELD1/=XUNDEF)
  ZW=1.
ELSEWHERE
  ZW=0.
END WHERE
!
!* weighted FIELD
!
ALLOCATE(ZW_FIELD(IIU,IJU))
ZW_FIELD=ZW*PFIELD1
!
!-------------------------------------------------------------------------------
!
!*       1.     FIELD type at grid mesh interfaces (in X directions)
!               ----------------------------------
!
ALLOCATE(ZFIELD_X(IIU+1,IJU))
!
!*       1.1    Standard case
!               -------------
!
IF (IIU>1)                                                      &
ZFIELD_X(2:IIU  ,:) =  (ZW_FIELD(1:IIU-1,:)+ZW_FIELD(2:IIU,:))  &
                    / MAX(ZW      (1:IIU-1,:)+ZW      (2:IIU,:),ZEPS)  
ZFIELD_X(1      ,:) =         ZW_FIELD(1  ,:)
ZFIELD_X(  IIU+1,:) =         ZW_FIELD(IIU,:)
!
!
!*       1.2    FIELD type value is 0 in the grid mesh
!               --------------------------------------
!
WHERE ( PFIELD1(1:IIU,:)==0.)
  ZFIELD_X(1:IIU,:)  = 0.
END WHERE
!
WHERE ( PFIELD1(1:IIU,:)==0.)
  ZFIELD_X(2:IIU+1,:)  = 0.
END WHERE
!
!-------------------------------------------------------------------------------
!
!*       2.     FIELD type at grid mesh interfaces (in X directions)
!               ----------------------------------
!
ALLOCATE(ZFIELD_Y(IIU,IJU+1))
!
!*       2.1    Standard case
!               -------------
!
IF (IJU>1)                                                     &
ZFIELD_Y(:,2:IJU  ) =  (ZW_FIELD(:,1:IJU-1)+ZW_FIELD(:,2:IJU)) &
                    / MAX(ZW      (:,1:IJU-1)+ZW      (:,2:IJU),ZEPS)  
ZFIELD_Y(:,1      ) =       ZW_FIELD(:,1      )
ZFIELD_Y(:,  IJU+1) =       ZW_FIELD(:,  IJU  )
!
!
!*       2.3    FIELD type value is 0 in the grid mesh
!               --------------------------------------
!
WHERE ( PFIELD1(:,1:IJU)==0.)
  ZFIELD_Y(:,1:IJU)  = 0.
END WHERE
!
WHERE ( PFIELD1(:,1:IJU)==0.)
  ZFIELD_Y(:,2:IJU+1)  = 0.
END WHERE
!
!-------------------------------------------------------------------------------
!
!*       3.     FIELD type at grid mesh corners
!               -------------------------------
!
ALLOCATE(ZFIELD_XY(IIU+1,IJU+1))
!
!*       3.1    Standard case
!               -------------
!

IF (IIU>1 .AND. IJU>1)                                       &
ZFIELD_XY(2:IIU  ,2:IJU  ) =  (  ZW_FIELD(1:IIU-1,1:IJU-1)   &
                                 + ZW_FIELD(1:IIU-1,2:IJU  )   &
                                 + ZW_FIELD(2:IIU  ,1:IJU-1)   &
                                 + ZW_FIELD(2:IIU  ,2:IJU  ) ) &
                           / MAX(  ZW      (1:IIU-1,1:IJU-1)   &
                                 + ZW      (1:IIU-1,2:IJU  )   &
                                 + ZW      (2:IIU  ,1:IJU-1)   &
                                 + ZW      (2:IIU  ,2:IJU  ) , ZEPS)  
!
IF (IJU>1)                                                   &
ZFIELD_XY(1      ,2:IJU  ) = (  ZW_FIELD(1       ,1:IJU-1)   &
                                + ZW_FIELD(1       ,2:IJU  ) ) &
                          / MAX(  ZW      (1       ,1:IJU-1)   &
                                + ZW      (1       ,2:IJU  ) , ZEPS)  
!
IF (IJU>1)                                                   &
ZFIELD_XY(  IIU+1,2:IJU  ) = (  ZW_FIELD(IIU     ,1:IJU-1)   &
                                + ZW_FIELD(IIU     ,2:IJU  ) ) &
                          / MAX(  ZW      (IIU     ,1:IJU-1)   &
                                + ZW      (IIU     ,2:IJU  ) , ZEPS)  
!
IF (IIU>1)                                                   &
ZFIELD_XY(2:IIU  ,1      ) = (   ZW_FIELD(1:IIU-1,1      )   &
                                 + ZW_FIELD(2:IIU  ,1      ) ) &
                          / MAX(   ZW      (1:IIU-1,1      )   &
                                 + ZW      (2:IIU  ,1      ) , ZEPS)  
!
IF (IIU>1)                                                   &
ZFIELD_XY(2:IIU  ,IJU+1  ) = (   ZW_FIELD(1:IIU-1,IJU    )   &
                                 + ZW_FIELD(2:IIU  ,IJU    ) ) &
                          / MAX(   ZW      (1:IIU-1,IJU    )   &
                                 + ZW      (2:IIU  ,IJU    ) , ZEPS)  
!
ZFIELD_XY(1      ,1      ) =       (   PFIELD1(1      ,1      ) )
ZFIELD_XY(IIU+1  ,1      ) =       (   PFIELD1(IIU    ,1      ) )
ZFIELD_XY(1      ,IJU+1  ) =       (   PFIELD1(1      ,IJU    ) )
ZFIELD_XY(IIU+1  ,IJU+1  ) =       (   PFIELD1(IIU    ,IJU    ) )
!
!*       3.2    FIELD type value is 0 in one grid mesh
!               --------------------------------------
!
WHERE ( PFIELD1(1:IIU,1:IJU)==0.)
  ZFIELD_XY(1:IIU,1:IJU)  = 0.
END WHERE
!
WHERE ( PFIELD1(1:IIU,1:IJU)==0.)
  ZFIELD_XY(1:IIU,2:IJU+1)  = 0.
END WHERE
!
WHERE ( PFIELD1(1:IIU,1:IJU)==0.)
  ZFIELD_XY(2:IIU+1,1:IJU)  = 0.
END WHERE
!
WHERE ( PFIELD1(1:IIU,1:IJU)==0.)
  ZFIELD_XY(2:IIU+1,2:IJU+1)  = 0.
END WHERE
!
!-------------------------------------------------------------------------------
!
!*       4.     Coordinates of points between input grid points
!               -----------------------------------------------
!
IF (IIU>1) THEN
  ZX(IIU+1) = 1.5*PX1(IIU)    -0.5*PX1(IIU-1)
  ZX(2:IIU) = 0.5*PX1(1:IIU-1)+0.5*PX1(2:IIU)
  ZX(1)     = 1.5*PX1(1)      -0.5*PX1(2)
ELSE
  ZX(1)     = PX1(1) - 1.E6 ! uniform field in X direction if only 1 point is
  ZX(2)     = PX1(1) + 1.E6 ! available. Arbitrary mesh length of 2000km assumed
END IF
!
IF (IJU>1) THEN
  ZY(IJU+1) = 1.5*PY1(IJU)    -0.5*PY1(IJU-1)
  ZY(2:IJU) = 0.5*PY1(1:IJU-1)+0.5*PY1(2:IJU)
  ZY(1)     = 1.5*PY1(1)      -0.5*PY1(2)
ELSE
  ZY(1)     = PY1(1) - 1.E6 ! uniform field in Y direction if only 1 point is
  ZY(2)     = PY1(1) + 1.E6 ! available. Arbitrary mesh length of 2000km assumed
END IF
!
!-------------------------------------------------------------------------------
!
!*       5.     Interpolation
!               -------------
!
PFIELD2(:) = XUNDEF
!
!* loop on all output grid points
!
IF (LHOOK) CALL DR_HOOK('BILIN_1',1,ZHOOK_HANDLE)
IF (LHOOK) CALL DR_HOOK('BILIN_2',0,ZHOOK_HANDLE)
!
ICI(:) = 0
ICJ(:) = 0
!$OMP PARALLEL DO PRIVATE(JL,JJ)
DO JL=1,SIZE(PFIELD2)
  DO JJ=SIZE(ZX),1,-1
    IF (ZX(JJ)<=PX2(JL)) THEN
      ICI(JL) = JJ
      EXIT
    ENDIF
  ENDDO
  DO JJ=SIZE(ZY),1,-1
    IF (ZY(JJ)<=PY2(JL)) THEN
      ICJ(JL) = JJ
      EXIT
    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('BILIN_2',1,ZHOOK_HANDLE)
IF (LHOOK) CALL DR_HOOK('BILIN_3',0,ZHOOK_HANDLE)

DO JL=1,SIZE(PFIELD2,1)
!
!* interpolation weights in X direction
!
  JI=ICI(JL)
  JI=MAX(MIN(JI,IIU),1)
  IF (PX1(JI)<=PX2(JL)) THEN
    ZC2_X = (PX2(JL)-ZX(JI+1))/(PX1(JI)-ZX(JI+1))
    ZC2_X = MAX(MIN(ZC2_X,1.),0.)
    ZC3_X = 1. - ZC2_X
    ZC1_X = 0.
  ELSE
    ZC2_X = (PX2(JL)-ZX(JI))/(PX1(JI)-ZX(JI))
    ZC2_X = MAX(MIN(ZC2_X,1.),0.)
    ZC1_X = 1. - ZC2_X
    ZC3_X = 0.
  END IF
!
!  interpolation weights in Y direction
!
  JJ=ICJ(JL)
  JJ=MAX(MIN(JJ,IJU),1)
  IF (PY1(JJ)<=PY2(JL)) THEN
    ZC2_Y = (PY2(JL)-ZY(JJ+1))/(PY1(JJ)-ZY(JJ+1))
    ZC2_Y = MAX(MIN(ZC2_Y,1.),0.)
    ZC3_Y = 1. - ZC2_Y
    ZC1_Y = 0.
  ELSE
    ZC2_Y = (PY2(JL)-ZY(JJ))/(PY1(JJ)-ZY(JJ))
    ZC2_Y = MAX(MIN(ZC2_Y,1.),0.)
    ZC1_Y = 1. - ZC2_Y
    ZC3_Y = 0.
  END IF
!
!* interpolation
!
  IF(PFIELD1(JI,JJ) /= XUNDEF)                       &
       PFIELD2(JL) =                                   &
            ZC1_Y * (   ZC1_X * ZFIELD_XY(JI  ,JJ  )   &
                      + ZC2_X * ZFIELD_Y (JI  ,JJ  )   &
                      + ZC3_X * ZFIELD_XY(JI+1,JJ  ) ) &
          + ZC2_Y * (   ZC1_X * ZFIELD_X (JI  ,JJ  )   &
                      + ZC2_X * PFIELD1  (JI  ,JJ  )   &
                      + ZC3_X * ZFIELD_X (JI+1,JJ  ) ) &
          + ZC3_Y * (   ZC1_X * ZFIELD_XY(JI  ,JJ+1)   &
                      + ZC2_X * ZFIELD_Y (JI  ,JJ+1)   &
                      + ZC3_X * ZFIELD_XY(JI+1,JJ+1) )  

END DO
!
IF (LHOOK) CALL DR_HOOK('BILIN_3',1,ZHOOK_HANDLE)
IF (LHOOK) CALL DR_HOOK('BILIN_4',0,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
DEALLOCATE(ZW)
DEALLOCATE(ZW_FIELD)
DEALLOCATE(ZFIELD_X )
DEALLOCATE(ZFIELD_Y )
DEALLOCATE(ZFIELD_XY)
!
!-------------------------------------------------------------------------------
!
WHERE(ABS(PFIELD2-XUNDEF)<1.E-6) PFIELD2=XUNDEF
!
!------------------------------------------------------------------------------
!
!*     6.   EXTRAPOLATIONS IF SOME POINTS WERE NOT INTERPOLATED
!           ---------------------------------------------------
!
!* no missing point
IF (COUNT(PFIELD2(:)==XUNDEF .AND. OINTERP(:))==0) THEN
  IF (LHOOK) CALL DR_HOOK('BILIN',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!* no data point
IF (COUNT(PFIELD1(:,:)/=XUNDEF)==0) THEN
  IF (LHOOK) CALL DR_HOOK('BILIN',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
WRITE(KLUOUT,*) ' Remaining horizontal extrapolations'
WRITE(KLUOUT,*) ' Total number of input data     : ',COUNT(PFIELD1(:,:)/=XUNDEF)
WRITE(KLUOUT,*) ' Number of points to interpolate: ',COUNT(PFIELD2(:)==XUNDEF .AND. OINTERP(:))
!
!* input grid coordinates
!
ALLOCATE(ZX1(IIU*IJU))
ALLOCATE(ZY1(IIU*IJU))
ALLOCATE(ZFIELD1(IIU*IJU))
IIN=0
DO JJ=1,IJU
  DO JI=1,IIU
    IIN = IIN +1
    ZX1    (IIN) = PX1    (JI)
    ZY1    (IIN) = PY1       (JJ)
    ZFIELD1(IIN) = PFIELD1(JI,JJ)
  END DO
END DO
!
CALL HOR_EXTRAPOL_SURF(KLUOUT,'XY  ',ZY1,ZX1,ZFIELD1,PY2,PX2,PFIELD2,OINTERP)
!
DEALLOCATE(ZX1)
DEALLOCATE(ZY1)
DEALLOCATE(ZFIELD1)
IF (LHOOK) CALL DR_HOOK('BILIN_4',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE SFXBILIN

END SUBROUTINE BILIN


