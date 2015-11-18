! Library:util $RCSfile: TURNWI.f,v $, $Revision: 1.1 $
! checked in by $Author: GCats $ at $Date: 1996/09/06 14:36:57 $
! $State: Stable $, $Locker:  $
! $Log: TURNWI.f,v $
! Revision 1.1  1996/09/06 14:36:57  GCats
! Created from util.apl, HIRLAM version 2.5.6, by Gerard Cats
!
!<A NAME="header">
      SUBROUTINE TURNWI(PUARG,PVARG,PURES,PVRES,PA,PB,PC,PD,            &
     &                  PXREG,PYREG,PXROT,PYROT,KXDIM,KYDIM,KX,KY,      &
     &                  PXCEN,PYCEN,KCALL)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
!-----------------------------------------------------------------------
!
!*    TURN HORIZONTAL VELOCITY COMPONENTS BETWEEN REGULAR AND
!*    ROTATED SPHERICAL COORDINATES.
!
!*    PUARG(KXDIM,KYDIM) : INPUT U COMPONENTS
!*    PVARG(KXDIM,KYDIM) : INPUT V COMPONENTS
!*    PURES(KXDIM,KYDIM) : OUTPUT U COMPONENTS
!*    PVRES(KXDIM,KYDIM) : OUTPUT V COMPONENTS
!*    PA(KXDIM,KYDIM)    : TRANSFORMATION COEFFICIENTS
!*    PB(KXDIM,KYDIM)    :    -"-
!*    PC(KXDIM,KYDIM)    :    -"-
!*    PD(KXDIM,KYDIM)    :    -"-
!*    PXREG(KXDIM,KYDIM) : REGULAR LONGITUDES
!*    PYREG(KXDIM,KYDIM) : REGULAR LATITUDES
!*    PXROT(KXDIM,KYDIM) : ROTATED LONGITUDES
!*    PYROT(KXDIM,KYDIM) : ROTATED LATITUDES
!*    KXDIM              : DIMENSION IN THE X (LONGITUDE) DIRECTION
!*    KYDIM              : DIMENSION IN THE Y (LATITUDE) DIRECTION
!*    KX                 : NUMBER OF GRIDPOINTS IN THE X DIRECTION
!*    KY                 : NUMBER OF GRIDPOINTS IN THE Y DIRECTION
!*    PXCEN              : REGULAR LONGITUDE OF THE SOUTH POLE OF THE
!*                         TRANSFORMED GRID
!*    PYCEN              : REGULAR LATITUDE OF THE SOUTH POLE OF THE
!*                         TRANSFORMED GRID
!*    KCALL=-2 OR 2      : PREPARATION OF COEFFICIENTS.
!*    KCALL=-1 OR 1      : MULTIPLICATION AFTER PREPARATIONS.
!*
!*    KCALL < 0          : FIND WIND COMPONENTS IN REGULAR COORDINATES
!*                         FROM WIND COMPONENTS IN ROTATED COORDINATES
!*    KCALL > 0          : FIND WIND COMPONENTS IN ROTATED COORDINATES
!*                         FROM WIND COMPONENTS IN REGULAR COORDINATES
!*    NOTE THAT ALL COORDINATES ARE GIVEN IN DEGREES N AND DEGREES E.
!*       (NEGATIVE VALUES FOR S AND W)
!
!*    J.E. HAUGEN   HIRLAM   JUNE -92
!
!-----------------------------------------------------------------------
!
      INTEGER(KIND=jpim) KXDIM,KYDIM,KX,KY,KCALL
      REAL(KIND=jprb) PUARG(KXDIM,KYDIM),PVARG(KXDIM,KYDIM),            &
     &     PURES(KXDIM,KYDIM),PVRES(KXDIM,KYDIM),                       &
     &        PA(KXDIM,KYDIM),   PB(KXDIM,KYDIM),                       &
     &        PC(KXDIM,KYDIM),   PD(KXDIM,KYDIM),                       &
     &     PXREG(KXDIM,KYDIM),PYREG(KXDIM,KYDIM),                       &
     &     PXROT(KXDIM,KYDIM),PYROT(KXDIM,KYDIM)
      REAL(KIND=jprb) PXCEN,PYCEN
!
!-----------------------------------------------------------------------
!
      INTEGER(KIND=jpim) JY,JX
      REAL(KIND=jprb) PI,ZRAD,ZSYC,ZCYC,ZSXREG,ZCXREG,ZSYREG,ZCYREG,    &
     &     ZXMXC,ZSXMXC,ZCXMXC,ZSXROT,ZCXROT,ZSYROT,ZCYROT
!
!-----------------------------------------------------------------------
!
      IF (KCALL .EQ. 1 .OR. KCALL .EQ. -1) THEN
!
!*    MULTIPLICATION BETWEEN REGULAR AND ROTATED SPHERICAL GRID
!
      DO JY = 1,KY
      DO JX = 1,KX
!
      PURES(JX,JY) = PA(JX,JY)*PUARG(JX,JY) + PB(JX,JY)*PVARG(JX,JY)
      PVRES(JX,JY) = PC(JX,JY)*PUARG(JX,JY) + PD(JX,JY)*PVARG(JX,JY)
!
      ENDDO
      ENDDO
!
      ELSEIF (KCALL .EQ. 2) THEN
!<A NAME="n10">
!*    PRECALCULATE MATRIXES FROM REGULAR TO ROTATED GRID
!
      PI = 4._jprb*ATAN(1._jprb)
      ZRAD = PI/180._jprb
      ZSYC = SIN(ZRAD*(PYCEN+90._jprb))
      ZCYC = COS(ZRAD*(PYCEN+90._jprb))
!
      DO JY = 1,KY
      DO JX = 1,KX
!
      ZSXREG = SIN(ZRAD*PXREG(JX,JY))
      ZCXREG = COS(ZRAD*PXREG(JX,JY))
      ZSYREG = SIN(ZRAD*PYREG(JX,JY))
      ZCYREG = COS(ZRAD*PYREG(JX,JY))
!
      ZXMXC  = ZRAD*(PXREG(JX,JY) - PXCEN)
      ZSXMXC = SIN(ZXMXC)
      ZCXMXC = COS(ZXMXC)
!
      ZSXROT = SIN(ZRAD*PXROT(JX,JY))
      ZCXROT = COS(ZRAD*PXROT(JX,JY))
      ZSYROT = SIN(ZRAD*PYROT(JX,JY))
      ZCYROT = COS(ZRAD*PYROT(JX,JY))
!
      PA(JX,JY) = ZCYC*ZSXMXC*ZSXROT + ZCXMXC*ZCXROT
      PB(JX,JY) = ZCYC*ZCXMXC*ZSYREG*ZSXROT - ZSYC*ZCYREG*ZSXROT -      &
     &            ZSXMXC*ZSYREG*ZCXROT
      PC(JX,JY) = ZSYC*ZSXMXC/ZCYROT
      PD(JX,JY) = (ZSYC*ZCXMXC*ZSYREG + ZCYC*ZCYREG)/ZCYROT
!
      ENDDO
      ENDDO
!
      ELSEIF (KCALL .EQ. -2) THEN
!<A NAME="n20">
!*    PRECALCULATE MATRIXES FROM ROTATED TO REGULAR GRID
!
      PI = 4._jprb*ATAN(1._jprb)
      ZRAD = PI/180._jprb
      ZSYC = SIN(ZRAD*(PYCEN+90._jprb))
      ZCYC = COS(ZRAD*(PYCEN+90._jprb))
!
      DO JY = 1,KY
      DO JX = 1,KX
!
      ZSXREG = SIN(ZRAD*PXREG(JX,JY))
      ZCXREG = COS(ZRAD*PXREG(JX,JY))
      ZSYREG = SIN(ZRAD*PYREG(JX,JY))
      ZCYREG = COS(ZRAD*PYREG(JX,JY))
!
      ZXMXC  = ZRAD*(PXREG(JX,JY) - PXCEN)
      ZSXMXC = SIN(ZXMXC)
      ZCXMXC = COS(ZXMXC)
!
      ZSXROT = SIN(ZRAD*PXROT(JX,JY))
      ZCXROT = COS(ZRAD*PXROT(JX,JY))
      ZSYROT = SIN(ZRAD*PYROT(JX,JY))
      ZCYROT = COS(ZRAD*PYROT(JX,JY))
!
      PA(JX,JY) = ZCXMXC*ZCXROT + ZCYC*ZSXMXC*ZSXROT
      PB(JX,JY) = ZCYC*ZSXMXC*ZCXROT*ZSYROT + ZSYC*ZSXMXC*ZCYROT -      &
     &            ZCXMXC*ZSXROT*ZSYROT
      PC(JX,JY) =-ZSYC*ZSXROT/ZCYREG
      PD(JX,JY) = (ZCYC*ZCYROT - ZSYC*ZCXROT*ZSYROT)/ZCYREG
!
      ENDDO
      ENDDO
!
      ELSE
      WRITE(6,'(1X,''INVALID KCALL IN TURNWI'')')
      STOP
      ENDIF
!
      RETURN
      END
