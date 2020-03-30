MODULE POLYGON_MOD

  USE PARKIND1           , ONLY : JPIM, JPRB
  USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
  USE YOMCST             , ONLY : RPI
  USE YOMCT0             , ONLY : LELAM


  IMPLICIT NONE
  PRIVATE

  PUBLIC T_POLYGON, POLYGON_EXPAND, POLYGON_CONTAINS, &
    & POLYGON_APPEND, POLYGON_COPY, POLYGON_SETUP, &
    & POLYGON_OPEN_SVG, POLYGON_CLOSE_SVG, POLYGON_PRINT_SVG

  TYPE T_BBOX
    REAL(KIND=JPRB)                       :: MINLAT,MAXLAT,MINLON,MAXLON
  END TYPE T_BBOX

  TYPE T_POLYGON
    INTEGER(KIND=JPIM)                    :: NALLOC=0_JPIM
    INTEGER(KIND=JPIM)                    :: LENGTH=0_JPIM
    REAL(KIND=JPRB),         ALLOCATABLE  :: POINTS(:,:)
    INTEGER(KIND=JPIM)                    :: NBOX=0_JPIM
    TYPE(T_BBOX)                          :: BOUNDING_BOX(2)

  END TYPE T_POLYGON

  INTEGER(KIND=JPIM), PARAMETER :: DIM_NUM = 2
  INTEGER(KIND=JPIM) ::  JNULCL

CONTAINS

  !------------------------------------------------------------------
  !
  SUBROUTINE POLYGON_APPEND (SELF, PLON, PLAT)
    !
    !     Purpose:
    !     --------
    !     Polygon build
    !
    !------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(T_POLYGON)    , INTENT(INOUT) ::  SELF
    REAL(KIND=JPRB)    , INTENT(IN)    ::  PLON,PLAT


    REAL(KIND=JPRB), ALLOCATABLE :: TMP(:,:)
    INTEGER(KIND=JPIM) :: NALLOC
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('POLYGON_APPEND',0,ZHOOK_HANDLE)

    SELF%LENGTH = SELF%LENGTH+1
    IF ( SELF%NALLOC < SELF%LENGTH ) THEN
      IF ( SELF%NALLOC > 0 ) THEN
        ALLOCATE(TMP(2,SELF%NALLOC))
        TMP(:,1:SELF%NALLOC)=SELF%POINTS(:,1:SELF%NALLOC)
        DEALLOCATE(SELF%POINTS)
      ENDIF
      NALLOC=SELF%NALLOC+10
      ALLOCATE(SELF%POINTS(2,NALLOC))
      IF ( SELF%NALLOC > 0 ) THEN
        SELF%POINTS(:,1:SELF%NALLOC)=TMP(:,1:SELF%NALLOC)
        DEALLOCATE(TMP)
      ENDIF
      SELF%NALLOC=NALLOC
    ENDIF

    SELF%POINTS(1,SELF%LENGTH)=PLON
    SELF%POINTS(2,SELF%LENGTH)=PLAT

    IF (LHOOK) CALL DR_HOOK('POLYGON_APPEND',1,ZHOOK_HANDLE)

  END SUBROUTINE POLYGON_APPEND

  !------------------------------------------------------------------
  !
  SUBROUTINE POLYGON_SETUP (SELF)
    !
    !     Purpose:
    !     --------
    !     Polygon setup
    !
    !------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(T_POLYGON)    , INTENT(INOUT) ::  SELF

    REAL(KIND=JPRB)    :: MINLON,MAXLON,PIX2
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('POLYGON_SETUP',0,ZHOOK_HANDLE)

    IF (.NOT.LELAM) THEN
      PIX2=2.0_JPRB*RPI
      MINLON = MINVAL(SELF%POINTS(1,1:SELF%LENGTH))
      MAXLON = MAXVAL(SELF%POINTS(1,1:SELF%LENGTH))

      SELF%BOUNDING_BOX(:)%MAXLAT = MAXVAL(SELF%POINTS(2,1:SELF%LENGTH))
      SELF%BOUNDING_BOX(:)%MINLAT = MINVAL(SELF%POINTS(2,1:SELF%LENGTH))

      IF (MINLON<0.0_JPRB.AND.MAXLON>PIX2) THEN
        SELF%NBOX=2
        SELF%BOUNDING_BOX(1)%MINLON = MINLON
        SELF%BOUNDING_BOX(1)%MAXLON = MAXLON
        SELF%BOUNDING_BOX(2)%MINLON = 0.0_JPRB
        SELF%BOUNDING_BOX(2)%MAXLON = 0.0_JPRB
      ELSE IF (MINLON<0.0_JPRB.OR.MAXLON>PIX2) THEN
        SELF%NBOX=2
        SELF%BOUNDING_BOX(1)%MINLON = -EPSILON(PIX2)
        SELF%BOUNDING_BOX(1)%MAXLON = MOD(MOD(MAXLON,PIX2)+PIX2,PIX2)
        SELF%BOUNDING_BOX(2)%MINLON = MOD(MOD(MINLON,PIX2)+PIX2,PIX2)
        SELF%BOUNDING_BOX(2)%MAXLON = PIX2 + EPSILON(PIX2)
      ELSE
        SELF%NBOX=1
        SELF%BOUNDING_BOX(1)%MINLON = MINLON
        SELF%BOUNDING_BOX(1)%MAXLON = MAXLON
      ENDIF
    ENDIF

    IF (LHOOK) CALL DR_HOOK('POLYGON_SETUP',1,ZHOOK_HANDLE)

  END SUBROUTINE POLYGON_SETUP

  !------------------------------------------------------------------
  !
  SUBROUTINE POLYGON_COPY (SELF, OTHER)
    !
    !     Purpose:
    !     --------
    !     Polygon copy
    !
    !------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(T_POLYGON)    , INTENT(INOUT) ::  SELF
    TYPE(T_POLYGON)    , INTENT(IN)    ::  OTHER

    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('POLYGON_COPY',0,ZHOOK_HANDLE)

    SELF%NALLOC = OTHER%NALLOC
    SELF%LENGTH = OTHER%LENGTH
    ALLOCATE(SELF%POINTS(2,SELF%NALLOC))
    SELF%POINTS(:,1:SELF%LENGTH) = OTHER%POINTS(:,1:SELF%LENGTH)

    SELF%BOUNDING_BOX = OTHER%BOUNDING_BOX
    SELF%NBOX = OTHER%NBOX

    IF (LHOOK) CALL DR_HOOK('POLYGON_COPY',1,ZHOOK_HANDLE)

  END SUBROUTINE POLYGON_COPY

  !------------------------------------------------------------------
  !
  SUBROUTINE POLYGON_EXPAND(SELF,H)
    !
    !     Purpose:
    !     --------
    !     Polygon expansion
    !
    !------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(T_POLYGON)      , INTENT(INOUT) ::  SELF
    REAL(KIND=JPRB)      , INTENT(IN)    ::  H

    REAL(KIND=JPRB)    ::  ANGLE,H2,P4(DIM_NUM)
    INTEGER(KIND=JPIM) ::  I,IM1,IP1
    REAL(KIND=JPRB)    ::  ZHOOK_HANDLE
    REAL(KIND=JPRB)    ::  NEWPOLY(DIM_NUM,SELF%LENGTH)

    IF (LHOOK) CALL DR_HOOK('POLYGON_EXPAND',0,ZHOOK_HANDLE)

    !
    !  CONSIDER EACH ANGLE, FORMED BY THE NODES P(I-1), P(I), P(I+1).
    !
    DO I = 1, SELF%LENGTH
      IM1 = I4_WRAP ( I-1, 1, SELF%LENGTH )
      IP1 = I4_WRAP ( I+1, 1, SELF%LENGTH )
      !
      !        P1
      !        /
      !       /   P4
      !      /  .
      !     / .
      !    P2--------->P3
      !
      CALL ANGLE_HALF_2D ( SELF%POINTS(1:DIM_NUM,IM1), SELF%POINTS(1:DIM_NUM,I), &
        & SELF%POINTS(1:DIM_NUM,IP1), P4 )
      !
      !  COMPUTE THE VALUE OF THE HALF ANGLE.
      !
      ANGLE = ANGLE_RAD_2D ( SELF%POINTS(1:DIM_NUM,IM1), SELF%POINTS(1:DIM_NUM,I), P4(1:DIM_NUM) )
      !
      !  THE STEPSIZE ALONG THE RAY MUST BE ADJUSTED SO THAT THE SIDES
      !  MOVE OUT BY H.
      !
      H2 = H / SIN ( ANGLE )
      NEWPOLY(1:DIM_NUM,I) = SELF%POINTS(1:DIM_NUM,I) - H2 * ( P4(1:DIM_NUM) - SELF%POINTS(1:DIM_NUM,I) )
    ENDDO

    SELF%POINTS(1:DIM_NUM,1:SELF%LENGTH) = NEWPOLY(1:DIM_NUM,1:SELF%LENGTH)

    IF (LHOOK) CALL DR_HOOK('POLYGON_EXPAND',1,ZHOOK_HANDLE)

  END SUBROUTINE POLYGON_EXPAND

  !------------------------------------------------------------------
  !
  SUBROUTINE POLYGON_CONTAINS (SELF,PLON,PLAT,LDINSIDE)
    !
    !     Purpose:
    !     --------
    !     Test if point P is in polygon V
    !
    !------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(T_POLYGON)    , INTENT(IN)  ::  SELF
    REAL(KIND=JPRB)    , INTENT(IN)  ::  PLON,PLAT
    LOGICAL            , INTENT(OUT) ::  LDINSIDE

    LOGICAL            ::  LLINSIDE_BBOX(2)
    INTEGER(KIND=JPIM) ::  IBOX
    REAL(KIND=JPRB)    ::  ZHOOK_HANDLE

    LDINSIDE=.FALSE.

    IF (LELAM) THEN
      CALL POLYGON_INSIDE(SELF%POINTS,SELF%LENGTH,PLON,PLAT,LDINSIDE)
    ELSE
      LLINSIDE_BBOX=.FALSE.
      DO IBOX=1,SELF%NBOX
        CALL POLYGON_IN_BBOX(SELF%BOUNDING_BOX(IBOX),PLON,PLAT,LLINSIDE_BBOX(IBOX))
      ENDDO

      IF (ANY(LLINSIDE_BBOX)) THEN
        CALL POLYGON_INSIDE(SELF%POINTS,SELF%LENGTH,PLON,PLAT,LDINSIDE)
        IF (SELF%NBOX==2) THEN
          IF (.NOT.LDINSIDE) THEN
            CALL POLYGON_INSIDE(SELF%POINTS,SELF%LENGTH,PLON+2.0_JPRB*RPI,PLAT,LDINSIDE)
          ENDIF
          IF (.NOT.LDINSIDE) THEN
            CALL POLYGON_INSIDE(SELF%POINTS,SELF%LENGTH,PLON-2.0_JPRB*RPI,PLAT,LDINSIDE)
          ENDIF
        ENDIF
      ENDIF
    ENDIF

  END SUBROUTINE POLYGON_CONTAINS

  !------------------------------------------------------------------
  !
  SUBROUTINE POLYGON_INSIDE (POINTS,KLENGTH,PLON,PLAT,LDINSIDE)
    !
    !     Purpose:
    !     --------
    !     Test if point P is in polygon V
    !
    !------------------------------------------------------------------
    IMPLICIT NONE

    REAL(KIND=JPRB)    , INTENT(IN)  ::  POINTS(:,:)
    INTEGER(KIND=JPIM) , INTENT(IN)  ::  KLENGTH
    REAL(KIND=JPRB)    , INTENT(IN)  ::  PLON,PLAT
    LOGICAL            , INTENT(OUT) ::  LDINSIDE

    INTEGER(KIND=JPIM) ::  I,IP1
    REAL(KIND=JPRB)    ::  PX1,PX2,PY1,PY2,XINTS
    REAL(KIND=JPRB)    ::  ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('POLYGON_INSIDE',0,ZHOOK_HANDLE)

    LDINSIDE = .FALSE.
    PX1 = POINTS(1,1)
    PY1 = POINTS(2,1)
    XINTS = PLON - 1.0_JPRB

    DO I = 1, KLENGTH
      PX2 = POINTS(1,MOD(I,KLENGTH)+1)
      PY2 = POINTS(2,MOD(I,KLENGTH)+1)
      IF ( MIN ( PY1, PY2 ) < PLAT ) THEN
        IF ( PLAT <= MAX ( PY1, PY2 ) ) THEN
          IF ( PLON <= MAX ( PX1, PX2 ) ) THEN
            IF ( PY1 /= PY2 ) THEN
              XINTS = ( PLAT - PY1 ) * ( PX2 - PX1 ) / ( PY2 - PY1 ) + PX1
            ENDIF
            IF ( PX1 == PX2 .OR. PLON <= XINTS ) THEN
              LDINSIDE = .NOT. LDINSIDE
            ENDIF
          ENDIF
        ENDIF
      ENDIF
      PX1 = PX2
      PY1 = PY2
    ENDDO
    IF (LHOOK) CALL DR_HOOK('POLYGON_INSIDE',1,ZHOOK_HANDLE)

  END SUBROUTINE POLYGON_INSIDE

  !------------------------------------------------------------------
  !
  SUBROUTINE POLYGON_IN_BBOX (BBOX,PLON,PLAT,LDINSIDE)
    !
    !     Purpose:
    !     --------
    !     Test if point P is in the bounding box
    !
    !------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(T_BBOX)       , INTENT(IN)  ::  BBOX
    REAL(KIND=JPRB)    , INTENT(IN)  ::  PLON,PLAT
    LOGICAL            , INTENT(OUT) ::  LDINSIDE

    LDINSIDE = .TRUE.
    IF (PLON < BBOX%MINLON) THEN
      LDINSIDE=.FALSE.
    ELSE IF (PLON > BBOX%MAXLON) THEN
      LDINSIDE=.FALSE.
    ELSE IF ( PLAT < BBOX%MINLAT) THEN
      LDINSIDE=.FALSE.
    ELSE IF (PLAT > BBOX%MAXLAT) THEN
      LDINSIDE=.FALSE.
    ENDIF

  END SUBROUTINE POLYGON_IN_BBOX

  SUBROUTINE ANGLE_HALF_2D(P1,P2,P3,P4)
    IMPLICIT NONE

    REAL(KIND=JPRB)      , INTENT(IN)  ::  P1(2),P2(2),P3(2)
    REAL(KIND=JPRB)      , INTENT(OUT) ::  P4(2)

    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('ANGLE_HALF_2D',0,ZHOOK_HANDLE)

    P4(1:2) = 0.5_JPRB * ( &
      & ( P1(1:2) - P2(1:2) ) / SQRT ( SUM ( ( P1(1:2) - P2(1:2) )**2 ) ) + &
      & ( P3(1:2) - P2(1:2) ) / SQRT ( SUM ( ( P3(1:2) - P2(1:2) )**2 ) ) )
    P4(1:2) = P2(1:2) + P4(1:2) / SQRT ( SUM ( P4(1:2)**2 ) )

    IF (LHOOK) CALL DR_HOOK('ANGLE_HALF_2D',1,ZHOOK_HANDLE)

  END SUBROUTINE ANGLE_HALF_2D

  FUNCTION ANGLE_RAD_2D ( P1, P2, P3 )
    IMPLICIT NONE

    REAL(KIND=JPRB)  , INTENT(IN)  ::  P1(2),P2(2),P3(2)

    REAL(KIND=JPRB) ::  ANGLE_RAD_2D
    REAL(KIND=JPRB) ::  P(2)

    P(1) = ( P3(1) - P2(1) ) * ( P1(1) - P2(1) ) + &
      & ( P3(2) - P2(2) ) * ( P1(2) - P2(2) )
    P(2) = ( P3(1) - P2(1) ) * ( P1(2) - P2(2) ) - &
      & ( P3(2) - P2(2) ) * ( P1(1) - P2(1) )

    IF ( ALL ( P(1:2) == 0.0_JPRB)  ) THEN
      ANGLE_RAD_2D = 0.0_JPRB
      RETURN
    ENDIF

    ANGLE_RAD_2D = ATAN2 ( P(2), P(1) )
    IF ( ANGLE_RAD_2D < 0.0_JPRB ) THEN
      ANGLE_RAD_2D = ANGLE_RAD_2D + 2.0_JPRB * RPI
    ENDIF
    RETURN

  END FUNCTION ANGLE_RAD_2D

  FUNCTION I4_MODP ( I, J )
    IMPLICIT NONE

    INTEGER(KIND=JPIM), INTENT(IN) ::  I,J

    INTEGER(KIND=JPIM) ::  I4_MODP

#include "abor1.intfb.h"

    IF ( J == 0 ) THEN
      CALL ABOR1("POLYGON_MOD: BUG!!")
    END IF

    I4_MODP = MOD ( I, J )
    IF ( I4_MODP < 0 ) THEN
      I4_MODP = I4_MODP + ABS ( J )
    ENDIF
    RETURN

  END FUNCTION I4_MODP

  FUNCTION I4_WRAP ( IVAL, ILO, IHI )
    IMPLICIT NONE

    INTEGER(KIND=JPIM), INTENT(IN) ::  IVAL,ILO,IHI

    INTEGER(KIND=JPIM) ::  I4_WRAP
    INTEGER(KIND=JPIM) ::  JLO, WIDE, JHI

    JLO = MIN ( ILO, IHI )
    JHI = MAX ( ILO, IHI )
    WIDE = JHI - JLO + 1
    IF ( WIDE == 1 ) THEN
      I4_WRAP = JLO
    ELSE
      I4_WRAP = JLO + I4_MODP ( IVAL - JLO, WIDE )
    ENDIF
    RETURN

  END FUNCTION I4_WRAP

  SUBROUTINE POLYGON_OPEN_SVG(CPOLYFIL)
    IMPLICIT NONE

    CHARACTER(LEN=128)  , INTENT(IN)    :: CPOLYFIL
    LOGICAL ::  LLOPENED

    DO JNULCL=1,99
      INQUIRE(UNIT=JNULCL,OPENED=LLOPENED)
      IF (.NOT.LLOPENED) EXIT
    ENDDO
    OPEN (JNULCL, FILE=TRIM(CPOLYFIL), ACTION="WRITE", FORM="FORMATTED")
    WRITE(JNULCL,*) "<svg xmlns='http://www.w3.org/2000/svg'>"
  END SUBROUTINE POLYGON_OPEN_SVG

  SUBROUTINE POLYGON_CLOSE_SVG()
    IMPLICIT NONE
    WRITE(JNULCL,*) "</svg>"
    CLOSE(JNULCL)
  END SUBROUTINE POLYGON_CLOSE_SVG

  SUBROUTINE POLYGON_PRINT_SVG (SELF)
    IMPLICIT NONE

    TYPE(T_POLYGON)    , INTENT(IN) ::  SELF

    INTEGER(KIND=JPIM) ::  I

    WRITE(JNULCL,'(A86)') "<polygon stroke='black' stroke-width='0.01' fill='purple' fill-opacity='0.2' points='"
    DO I=1,SELF%LENGTH
      WRITE (JNULCL, '(F20.15,A1,F20.15,A1)' ) SELF%POINTS(1,I),",", SELF%POINTS(2,I)," "
    ENDDO
    WRITE(JNULCL,*) "'/>"

  END SUBROUTINE POLYGON_PRINT_SVG

END MODULE POLYGON_MOD

