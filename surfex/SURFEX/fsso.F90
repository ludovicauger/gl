!     #########
      SUBROUTINE FSSO(UG, USS)
!     #########################
!
!!*FSSO  computes the Fractional SSO slopes and aspect
!!
!!
!!    METHOD
!!    ------
!!    See Lott and Miller, 1997, QJRMS 101-127
!!    and Senkova et al, 2007
!!   
!!    AUTHOR
!!    ------
!!
!!    A.Mary        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    24/03/2015
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODI_GET_MESH_DIM
USE MODI_GET_ADJACENT_MESHES
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_CSTS,           ONLY : XPI
USE MODD_PGDWORK,        ONLY : NFSSO, XFSSQO, NFSSQO, XFLATRAD
USE MODD_PGD_GRID,       ONLY : NL, CGRID, XGRID_PAR, NGRID_PAR
USE MODD_SURF_ATM_GRID_n, ONLY : SURF_ATM_GRID_t 
USE MODD_SURF_ATM_SSO_n,  ONLY : SURF_ATM_SSO_t
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
TYPE(SURF_ATM_GRID_t), INTENT(INOUT) :: UG
TYPE(SURF_ATM_SSO_t), INTENT(INOUT) :: USS
!
!*    0.2    Declaration of indexes
!            ----------------------
!
INTEGER :: JL                             ! loop index on grid meshs
INTEGER, DIMENSION(NL) :: ILEFT           ! index of left   grid mesh 
INTEGER, DIMENSION(NL) :: IRIGHT          ! index of right  grid mesh 
INTEGER, DIMENSION(NL) :: ITOP            ! index of top    grid mesh 
INTEGER, DIMENSION(NL) :: IBOTTOM         ! index of bottom grid mesh
INTEGER, DIMENSION(USS%NSECTORS) :: IC           ! counting index
INTEGER                      :: JI,JJ,JK  ! indexes
!
!*    0.3    Declaration of working arrays
!            -----------------------------
!
LOGICAL, DIMENSION(0:NFSSO+1,0:NFSSO+1) :: LLSSQO  ! local flag array
REAL, DIMENSION(0:NFSSO+1,0:NFSSO+1)    :: ZSSQO   ! local work array
INTEGER                      :: NFSSO1       ! = NFSSO + 1
INTEGER                      :: NFSSO2       ! = NFSSO**2
REAL                         :: Z1NFSSO2     ! = 1/NFSSO**2
REAL, DIMENSION(NL)          :: ZDX          ! grid mesh size in x direction
REAL, DIMENSION(NL)          :: ZDY          ! grid mesh size in y direction
REAL                         :: ZM           ! local subscale M derivatives
REAL                         :: ZK           ! local subscale K derivatives
REAL                         :: ZL           ! local subscale L derivatives
REAL                         :: ZD           ! local subscale D derivatives
                                             ! cf. Senkova & Rontu 2013
REAL                         :: ZDHDX        ! local derivatives
REAL                         :: ZDHDY        ! local derivatives
REAL                         :: ZDXNFSSO     ! subscale resolution
REAL                         :: ZDYNFSSO     ! subscale resolution
REAL                         :: ZP,Z0,ZN     ! local shortcuts
REAL                         :: ZASPECT      ! local orographic parameters 
REAL                         :: ZSLOPE       ! local orographic parameters
REAL, DIMENSION(USS%NSECTORS,2)  :: ZSECTORS     ! aspect sectors delimitation :
                                             ! sector 1 being centered on North,
                                             ! with clockwise sense
REAL                         :: ZSECTOR_ANGLE! angle of one sector
REAL, DIMENSION(NL)          :: ZJPDIR   ! compass (cf. XJPDIR) (rad)

!
!*    0.4    Declaration of other local variables
!            ------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!----------------------------------------------------------------------------
!
!*    1.     Initializations
!            ---------------
!
IF (LHOOK) CALL DR_HOOK('FSSO',0,ZHOOK_HANDLE)

CALL GET_MESH_DIM(CGRID,NGRID_PAR,NL,XGRID_PAR,ZDX,ZDY,UG%XMESH_SIZE)
CALL GET_ADJACENT_MESHES(CGRID,NGRID_PAR,NL,XGRID_PAR,ILEFT,IRIGHT,ITOP,IBOTTOM)

! deg2radians conversions
ZJPDIR(:) = UG%XJPDIR(:) * XPI/180.
NFSSO1 = NFSSO+1
NFSSO2 = NFSSO*NFSSO
Z1NFSSO2 = 1./NFSSO2

! definition of sectors
ZSECTOR_ANGLE = 2.*XPI/USS%NSECTORS
ZSECTORS(1,1) = -ZSECTOR_ANGLE/2. ! first sector is centered on 0.0 rad
ZSECTORS(1,2) = ZSECTORS(1,1) + ZSECTOR_ANGLE ! then rotate by sector
DO JI=2,USS%NSECTORS
  ZSECTORS(JI,1) = ZSECTORS(JI-1,2)
  ZSECTORS(JI,2) = ZSECTORS(JI,1) + ZSECTOR_ANGLE
ENDDO

USS%XAVG_SLO(:) = 0.
USS%XSLOPE(:) = 0.
USS%XASPECT(:) = 0.
USS%XFRAC_DIR(:,:) = 0.
USS%XSLOPE_DIR(:,:) = 0.
!
!----------------------------------------------------------------------------
!
!*    2.     Loop on grid points
!            -------------------
!
DO JL=1,NL
  ! 2.1 - Slope and aspect at mesh scale
  ! ------------------------------------
  ! dH/dY
  IF (IBOTTOM(JL) /= 0 .AND. ITOP(JL) /= 0) THEN
    IF (USS%XAVG_ZS(ITOP(JL)) < XUNDEF .AND. USS%XAVG_ZS(IBOTTOM(JL)) < XUNDEF &
        .AND. USS%XAVG_ZS(JL) < XUNDEF) THEN
      ZDHDY = (USS%XAVG_ZS(ITOP(JL))-USS%XAVG_ZS(JL))/(ZDY(ITOP(JL))+ZDY(JL)) &
            + (USS%XAVG_ZS(JL)-USS%XAVG_ZS(IBOTTOM(JL)))/(ZDY(IBOTTOM(JL))+ZDY(JL))
    ELSE
      ZP = USS%XAVG_ZS(ITOP(JL))
      Z0 = USS%XAVG_ZS(JL)
      ZN = USS%XAVG_ZS(IBOTTOM(JL))
      IF (ZP == XUNDEF) ZP = 0.
      IF (Z0 == XUNDEF) Z0 = 0.
      IF (ZN == XUNDEF) ZN = 0.
      ZDHDY = (ZP-Z0)/(ZDY(ITOP(JL))+ZDY(JL)) &
            + (Z0-ZN)/(ZDY(IBOTTOM(JL))+ZDY(JL))
    ENDIF
  ELSEIF (ITOP(JL) == 0) THEN
    IF (USS%XAVG_ZS(IBOTTOM(JL)) < XUNDEF .AND. USS%XAVG_ZS(JL) < XUNDEF) THEN
      ZDHDY = 2.*(USS%XAVG_ZS(JL)-USS%XAVG_ZS(IBOTTOM(JL)))/(ZDY(IBOTTOM(JL))+ZDY(JL))
    ELSEIF (USS%XAVG_ZS(IBOTTOM(JL)) == XUNDEF .AND. USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDY = 0.
    ELSEIF (USS%XAVG_ZS(IBOTTOM(JL)) == XUNDEF) THEN
      ZDHDY = 2.*(USS%XAVG_ZS(JL)-0.)/(ZDY(IBOTTOM(JL))+ZDY(JL))
    ELSEIF (USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDY = 2.*(0.-USS%XAVG_ZS(IBOTTOM(JL)))/(ZDY(IBOTTOM(JL))+ZDY(JL))
    ENDIF
  ELSEIF (IBOTTOM(JL) == 0) THEN
    IF (USS%XAVG_ZS(ITOP(JL)) < XUNDEF .AND. USS%XAVG_ZS(JL) < XUNDEF) THEN
      ZDHDY = 2.*(USS%XAVG_ZS(ITOP(JL))-USS%XAVG_ZS(JL))/(ZDY(ITOP(JL))+ZDY(JL))
    ELSEIF (USS%XAVG_ZS(ITOP(JL)) == XUNDEF .AND. USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDY = 0.
    ELSEIF (USS%XAVG_ZS(ITOP(JL)) == XUNDEF) THEN
      ZDHDY = 2.*(0.-USS%XAVG_ZS(JL))/(ZDY(ITOP(JL))+ZDY(JL))
    ELSEIF (USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDY = 2.*(USS%XAVG_ZS(ITOP(JL))-0.)/(ZDY(ITOP(JL))+ZDY(JL))
    ENDIF
  ENDIF
  ! dH/dX
  IF (ILEFT(JL) /= 0 .AND. IRIGHT(JL) /= 0) THEN
    IF (USS%XAVG_ZS(IRIGHT(JL)) < XUNDEF .AND. USS%XAVG_ZS(ILEFT(JL)) < XUNDEF &
        .AND. USS%XAVG_ZS(JL) < XUNDEF) THEN
      ZDHDX = (USS%XAVG_ZS(IRIGHT(JL))-USS%XAVG_ZS(JL))/(ZDX(IRIGHT(JL))+ZDX(JL)) &
            + (USS%XAVG_ZS(JL)-USS%XAVG_ZS(ILEFT(JL)))/(ZDX(ILEFT(JL))+ZDX(JL))
    ELSE
      ZP = USS%XAVG_ZS(IRIGHT(JL))
      Z0 = USS%XAVG_ZS(JL)
      ZN = USS%XAVG_ZS(ILEFT(JL))
      IF (ZP == XUNDEF) ZP = 0.
      IF (Z0 == XUNDEF) Z0 = 0.
      IF (ZN == XUNDEF) ZN = 0.
      ZDHDX = (ZP-Z0)/(ZDX(IRIGHT(JL))+ZDX(JL)) &
            + (Z0-ZN)/(ZDX(ILEFT(JL))+ZDX(JL))
    ENDIF
  ELSEIF (ILEFT(JL) == 0) THEN
    IF (USS%XAVG_ZS(IRIGHT(JL)) < XUNDEF .AND. USS%XAVG_ZS(JL) < XUNDEF) THEN
      ZDHDX = 2.*(USS%XAVG_ZS(IRIGHT(JL))-USS%XAVG_ZS(JL))/(ZDX(IRIGHT(JL))+ZDX(JL))
    ELSEIF (USS%XAVG_ZS(IRIGHT(JL)) == XUNDEF .AND. USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDX = 0.
    ELSEIF (USS%XAVG_ZS(IRIGHT(JL)) == XUNDEF) THEN
      ZDHDX = 2.*(0.-USS%XAVG_ZS(JL))/(ZDX(IRIGHT(JL))+ZDX(JL))
    ELSEIF (USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDX = 2.*(USS%XAVG_ZS(IRIGHT(JL))-0.)/(ZDX(IRIGHT(JL))+ZDX(JL))
    ENDIF
  ELSEIF (IRIGHT(JL) == 0) THEN
    IF (USS%XAVG_ZS(ILEFT(JL)) /= XUNDEF .AND. USS%XAVG_ZS(JL) /= XUNDEF) THEN
      ZDHDX = 2.*(USS%XAVG_ZS(JL)-USS%XAVG_ZS(ILEFT(JL)))/(ZDX(ILEFT(JL))+ZDX(JL))
    ELSEIF (USS%XAVG_ZS(ILEFT(JL)) == XUNDEF .AND. USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDX = 0.
    ELSEIF (USS%XAVG_ZS(ILEFT(JL)) == XUNDEF) THEN
      ZDHDX = 2.*(USS%XAVG_ZS(JL)-0.)/(ZDX(ILEFT(JL))+ZDX(JL))
    ELSEIF (USS%XAVG_ZS(JL) == XUNDEF) THEN
      ZDHDX = 2.*(0.-USS%XAVG_ZS(ILEFT(JL)))/(ZDX(ILEFT(JL))+ZDX(JL))
    ENDIF
  ENDIF
  ! local derivatives (cf. Rontu & Sattler 2013 // hirlam.org)
  ZM = ZDHDX * ZDHDY
  ZK = 0.5 * (ZDHDX*ZDHDX + ZDHDY*ZDHDY)
  ZL = 0.5 * (ZDHDX*ZDHDX - ZDHDY*ZDHDY)
  ZD = SQRT(ZL*ZL + ZM*ZM)
  ! first compute the direction of maximum gradient w/r to X axis
  IF (ABS(ZM) > 1.E-12) THEN
    ZASPECT = ATAN((ZD - ZL)/ZM)
    IF (ZDHDX > 0.) THEN
      ZASPECT = ZASPECT + XPI
    ENDIF
  ELSE
    IF (ABS(ZDHDX) < 1.E-6) THEN
      IF (ZDHDY >= 0.) THEN
        ZASPECT = -XPI/2.
      ELSE
        ZASPECT = XPI/2.
      ENDIF
    ELSE
      IF (ZDHDX >= 0.) THEN
        ZASPECT = XPI
      ELSE
        ZASPECT = 0.
      ENDIF
    ENDIF
  ENDIF
  ! then:
  ! - (keeping trigonometric sign for angles)
  ! - set North (Y) to 0, instead of X (-XPI/2)
  ! - and rotate to true Geographic North (-ZJPDIR)
  ZASPECT = ZASPECT - XPI/2. - ZJPDIR(JL)
  ! - shift to clockwise sense
  ZASPECT = 2.*XPI - ZASPECT
  ! finally, shift in the expected window
  ZASPECT = MOD(ZASPECT, 2.*XPI)
  IF (ZASPECT < ZSECTORS(1,1)) THEN
    ZASPECT = ZASPECT + 2.*XPI
  ELSEIF (ZASPECT >= ZSECTORS(USS%NSECTORS,2)) THEN
    ZASPECT = ZASPECT - 2.*XPI
  ENDIF
  ! compute slope
  ZSLOPE = ATAN(SQRT(ZK+ZD))
  ! save
  USS%XSLOPE(JL) = ZSLOPE
  USS%XASPECT(JL) = ZASPECT

  ! 2.2 - SSO (or not) slope and aspect for orographic radiation (HLORORAD)
  ! -----------------------------------------------------------------------
  IF (ANY(NFSSQO(:,:,JL) == 0)) THEN ! we cannot compute subscale => use mesh scale values computed above
    DO JK=1,USS%NSECTORS
      IF (ZASPECT >= ZSECTORS(JK,1) .AND. ZASPECT < ZSECTORS(JK,2) &
          .AND. ZSLOPE > XFLATRAD) THEN
        USS%XFRAC_DIR(JL,JK) = 1.
        USS%XSLOPE_DIR(JL,JK) = ZSLOPE
        EXIT
      ENDIF
    ENDDO
    USS%XAVG_SLO(JL) = ZSLOPE
  ELSE ! (ALL(NSSQO(:,:,JL) /= 0)) => we can compute subscale (NFSSO^2 subboxes)
    ! set local SSO neighbouring
    ZSSQO(1:NFSSO,1:NFSSO) = XFSSQO(:,:,JL)
    LLSSQO(1:NFSSO,1:NFSSO) = NFSSQO(:,:,JL) /= 0
    IF (ILEFT(JL) /= 0) THEN
      ZSSQO(0,1:NFSSO) = XFSSQO(NFSSO,:,ILEFT(JL))
      LLSSQO(0,1:NFSSO) = NFSSQO(NFSSO,:,ILEFT(JL)) /= 0
    ELSE
      LLSSQO(0,1:NFSSO) = .FALSE.
    ENDIF
    IF (IRIGHT(JL) /= 0) THEN
      ZSSQO(NFSSO1,1:NFSSO) = XFSSQO(1,:,IRIGHT(JL))
      LLSSQO(NFSSO1,1:NFSSO) = NFSSQO(1,:,IRIGHT(JL)) /= 0
    ELSE
      LLSSQO(NFSSO1,1:NFSSO) = .FALSE.
    ENDIF
    IF (ITOP(JL) /= 0) THEN
      ZSSQO(1:NFSSO,NFSSO1) = XFSSQO(:,1,ITOP(JL))
      LLSSQO(1:NFSSO,NFSSO1) = NFSSQO(:,1,ITOP(JL)) /= 0
    ELSE
      LLSSQO(1:NFSSO,NFSSO1) = .FALSE.
    ENDIF
    IF (IBOTTOM(JL) /= 0) THEN
      ZSSQO(1:NFSSO,0) = XFSSQO(:,NFSSO,IBOTTOM(JL))
      LLSSQO(1:NFSSO,0) = NFSSQO(:,NFSSO,IBOTTOM(JL)) /= 0
    ELSE
      LLSSQO(1:NFSSO,0) = .FALSE.
    ENDIF
    IC(:) = 0
    ZDXNFSSO = ZDX(JL)/NFSSO
    ZDYNFSSO = ZDY(JL)/NFSSO
    DO JI=1,NFSSO
      DO JJ=1,NFSSO
        ! dH/dX
        IF (LLSSQO(JI-1,JJ) .AND. LLSSQO(JI+1,JJ)) THEN
          ZDHDX = (ZSSQO(JI+1,JJ)-ZSSQO(JI-1,JJ))/(2*ZDXNFSSO)
        ELSEIF (LLSSQO(JI-1,JJ)) THEN
          ZDHDX = (ZSSQO(JI,JJ)-ZSSQO(JI-1,JJ))/ZDXNFSSO
        ELSEIF (LLSSQO(JI+1,JJ)) THEN
          ZDHDX = (ZSSQO(JI+1,JJ)-ZSSQO(JI,JJ))/ZDXNFSSO
        ENDIF
        ! dH/dY
        IF (LLSSQO(JI,JJ-1) .AND. LLSSQO(JI,JJ+1)) THEN
          ZDHDY = (ZSSQO(JI,JJ+1)-ZSSQO(JI,JJ-1))/(2*ZDYNFSSO)
        ELSEIF (LLSSQO(JI,JJ-1)) THEN
          ZDHDY = (ZSSQO(JI,JJ)-ZSSQO(JI,JJ-1))/ZDYNFSSO
        ELSEIF (LLSSQO(JI,JJ+1)) THEN
          ZDHDY = (ZSSQO(JI,JJ+1)-ZSSQO(JI,JJ))/ZDYNFSSO
        ENDIF
        ! local derivatives (cf. Rontu & Sattler 2013 // hirlam.org)
        ZM = ZDHDX * ZDHDY
        ZK = 0.5 * (ZDHDX*ZDHDX + ZDHDY*ZDHDY)
        ZL = 0.5 * (ZDHDX*ZDHDX - ZDHDY*ZDHDY)
        ZD = SQRT(ZL*ZL + ZM*ZM)
        ! first compute the direction of maximum gradient w/r to X axis
        IF (ABS(ZM) > 1.E-12) THEN
          ZASPECT = ATAN((ZD - ZL)/ZM)
          IF (ZDHDX > 0.) THEN
            ZASPECT = ZASPECT + XPI
          ENDIF
        ELSE
          IF (ABS(ZDHDX) < 1.E-6) THEN
            IF (ZDHDY >= 0.) THEN
              ZASPECT = -XPI/2.
            ELSE
              ZASPECT = XPI/2.
            ENDIF
          ELSE
            IF (ZDHDX >= 0.) THEN
              ZASPECT = XPI
            ELSE
              ZASPECT = 0.
            ENDIF
          ENDIF
        ENDIF
        ! then:
        ! - (keeping trigonometric sign for angles)
        ! - set North (Y) to 0, instead of X (-XPI/2)
        ! - and rotate to true Geographic North (-ZJPDIR)
        ZASPECT = ZASPECT - XPI/2. - ZJPDIR(JL)
        ! - shift to clockwise sense
        ZASPECT = 2.*XPI - ZASPECT
        ! finally, shift in the expected window
        ZASPECT = MOD(ZASPECT,2*XPI)
        IF (ZASPECT < ZSECTORS(1,1)) THEN
          ZASPECT = ZASPECT + 2*XPI
        ELSEIF (ZASPECT >= ZSECTORS(USS%NSECTORS,2)) THEN
          ZASPECT = ZASPECT - 2*XPI
        ENDIF
        ! compute slope
        ZSLOPE = ATAN(SQRT(ZK+ZD))
        USS%XAVG_SLO(JL) = USS%XAVG_SLO(JL) + ZSLOPE
        DO JK=1,USS%NSECTORS
          IF (ZASPECT >= ZSECTORS(JK,1) .AND. ZASPECT < ZSECTORS(JK,2) &
              .AND. ZSLOPE > XFLATRAD) THEN
            USS%XFRAC_DIR(JL,JK) = USS%XFRAC_DIR(JL,JK) + Z1NFSSO2
            USS%XSLOPE_DIR(JL,JK) = USS%XSLOPE_DIR(JL,JK) + ZSLOPE
            IC(JK) = IC(JK) + 1
            EXIT
          ENDIF
        ENDDO
      ENDDO
    ENDDO
    USS%XAVG_SLO(JL) = USS%XAVG_SLO(JL) / NFSSO2
    DO JK=1,USS%NSECTORS
      IF (IC(JK) > 0) THEN
        USS%XSLOPE_DIR(JL,JK) = USS%XSLOPE_DIR(JL,JK)/IC(JK)
      ENDIF
    ENDDO
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('FSSO',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE FSSO
