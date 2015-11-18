! Library:util $RCSfile: REGROT.f,v $, $Revision: 1.1 $
! checked in by $Author: GCats $ at $Date: 1996/09/06 14:36:57 $
! $State: Stable $, $Locker:  $
! $Log: REGROT.f,v $
! Revision 1.1  1996/09/06 14:36:57  GCats
! Created from util.apl, HIRLAM version 2.5.6, by Gerard Cats
!
!<A NAME="header">
      SUBROUTINE REGROT(PXREG,PYREG,PXROT,PYROT,KXDIM,KYDIM,KX,KY,      &
     &                  PXCEN,PYCEN,KCALL)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
!-----------------------------------------------------------------------
!
!*    CONVERSION BETWEEN REGULAR AND ROTATED SPHERICAL COORDINATES.
!*
!*    PXREG     LONGITUDES OF THE REGULAR COORDINATES
!*    PYREG     LATITUDES OF THE REGULAR COORDINATES
!*    PXROT     LONGITUDES OF THE ROTATED COORDINATES
!*    PYROT     LATITUDES OF THE ROTATED COORDINATES
!*              ALL COORDINATES GIVEN IN DEGREES N (NEGATIVE FOR S)
!*              AND DEGREES E (NEGATIVE VALUES FOR W)
!*    KXDIM     DIMENSION OF THE GRIDPOINT FIELDS IN THE X-DIRECTION
!*    KYDIM     DIMENSION OF THE GRIDPOINT FIELDS IN THE Y-DIRECTION
!*    KX        NUMBER OF GRIDPOINT IN THE X-DIRECTION
!*    KY        NUMBER OF GRIDPOINTS IN THE Y-DIRECTION
!*    PXCEN     REGULAR LONGITUDE OF THE SOUTH POLE OF THE ROTATED GRID
!*    PYCEN     REGULAR LATITUDE OF THE SOUTH POLE OF THE ROTATED GRID
!*
!*    KCALL=-1: FIND REGULAR AS FUNCTIONS OF ROTATED COORDINATES.
!*    KCALL= 1: FIND ROTATED AS FUNCTIONS OF REGULAR COORDINATES.
!*
!*    J.E. HAUGEN   HIRLAM   JUNE -92
!
!-----------------------------------------------------------------------
!
      INTEGER(KIND=jpim) KXDIM,KYDIM,KX,KY,KCALL
      REAL(KIND=jprb) PXREG(KXDIM,KYDIM),PYREG(KXDIM,KYDIM),            &
     &     PXROT(KXDIM,KYDIM),PYROT(KXDIM,KYDIM),                       &
     &     PXCEN,PYCEN
!
!-----------------------------------------------------------------------
!
      REAL(KIND=jprb) PI,ZRAD,ZSYCEN,ZCYCEN,ZXMXC,ZSXMXC,ZCXMXC,ZSYREG, &
     &     ZCYREG,ZSYROT,ZCYROT,ZCXROT,ZSXROT,ZRADI
      INTEGER(KIND=jpim) JY,JX
!
!-----------------------------------------------------------------------
!
      PI = 4._jprb*ATAN(1._jprb)
      ZRAD = PI/180._jprb
      ZRADI = 1._jprb/ZRAD
      ZSYCEN = SIN(ZRAD*(PYCEN+90._jprb))
      ZCYCEN = COS(ZRAD*(PYCEN+90._jprb))
!
      IF (KCALL .EQ. 1) THEN
!
      DO JY = 1,KY
      DO JX = 1,KX
!
      ZXMXC  = ZRAD*(PXREG(JX,JY) - PXCEN)
      ZSXMXC = SIN(ZXMXC)
      ZCXMXC = COS(ZXMXC)
      ZSYREG = SIN(ZRAD*PYREG(JX,JY))
      ZCYREG = COS(ZRAD*PYREG(JX,JY))
      ZSYROT = ZCYCEN*ZSYREG - ZSYCEN*ZCYREG*ZCXMXC
      ZSYROT = MAX(ZSYROT,-1.0_jprb)
      ZSYROT = MIN(ZSYROT,+1.0_jprb)
!
      PYROT(JX,JY) = ASIN(ZSYROT)*ZRADI
!
      ZCYROT = COS(PYROT(JX,JY)*ZRAD)
      ZCXROT = (ZCYCEN*ZCYREG*ZCXMXC +                                  &
     &          ZSYCEN*ZSYREG)/ZCYROT
      ZCXROT = MAX(ZCXROT,-1.0_jprb)
      ZCXROT = MIN(ZCXROT,+1.0_jprb)
      ZSXROT = ZCYREG*ZSXMXC/ZCYROT
!
      PXROT(JX,JY) = ACOS(ZCXROT)*ZRADI
!
      IF (ZSXROT .LT. 0.0_jprb) PXROT(JX,JY) = -PXROT(JX,JY)
!
      ENDDO
      ENDDO
!
      ELSEIF (KCALL .EQ. -1) THEN
!
      DO JY = 1,KY
      DO JX = 1,KX
!
      ZSXROT = SIN(ZRAD*PXROT(JX,JY))
      ZCXROT = COS(ZRAD*PXROT(JX,JY))
      ZSYROT = SIN(ZRAD*PYROT(JX,JY))
      ZCYROT = COS(ZRAD*PYROT(JX,JY))
      ZSYREG = ZCYCEN*ZSYROT + ZSYCEN*ZCYROT*ZCXROT
      ZSYREG = MAX(ZSYREG,-1.0_jprb)
      ZSYREG = MIN(ZSYREG,+1.0_jprb)
!
      PYREG(JX,JY) = ASIN(ZSYREG)*ZRADI
!
      ZCYREG = COS(PYREG(JX,JY)*ZRAD)
      ZCXMXC = (ZCYCEN*ZCYROT*ZCXROT -                                  &
     &          ZSYCEN*ZSYROT)/ZCYREG
      ZCXMXC = MAX(ZCXMXC,-1.0_jprb)
      ZCXMXC = MIN(ZCXMXC,+1.0_jprb)
      ZSXMXC = ZCYROT*ZSXROT/ZCYREG
      ZXMXC  = ACOS(ZCXMXC)*ZRADI
      IF (ZSXMXC .LT. 0.0_jprb) ZXMXC = -ZXMXC
!
      PXREG(JX,JY) = ZXMXC + PXCEN
!
      ENDDO
      ENDDO
!
      ELSE
      WRITE(6,'(1X,''INVALID KCALL IN REGROT'')')
      STOP
      ENDIF
!
      RETURN
      END
