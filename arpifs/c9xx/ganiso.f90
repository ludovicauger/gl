
      SUBROUTINE GANISO(KPDG,P1,P2,P3,PGAMA,PTHETA)

!     PURPOSE
!     -------

!     This routine calculates the anisotropy coefficient and direction of the
!     principal axis of topography in GAUSS grid square,which are used in
!     parametrisation of the gravity wave drag.

!**   INTERFACE

!     CALL GANISO(KPDG,P1,P2,P3,PGAMA,PTHETA)

!         KPDG-Number of points of grid Gauss
!         P1,P2,P3-Input field with the components of topographic gradient
!                 correlation tensor
!         PGAMA-Output field-the anisotropy coefficient of orography in GAUSS
!               grid square(square value)
!         PTHETA-Output field-angle from x-axis to the principal axis of oro-
!                graphy in GAUSS grid square(radians)


!     METHOD
!     ------

!     Using the total topographic gradient correlation tensor(its eigen
!     values and eigen vectors )  the anisotropy coefficient and the direction
!     of principal axis of topography are calculated .
!     When the tensor is isotropic, the anisotropy is 1 and the direction is 0.
!     isotropy.

!     EXTERNAL
!     --------

!     NONE

!     AUTHORS
!     -------

!     E. Cordoneanu and M. Deque 92-02-15


      USE YOMCST   , ONLY : RPI
      USE YOMDIM   , ONLY : NDGL
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NSTTYP
      USE YOMGC    , ONLY : GNORDL   ,GNORDM

      IMPLICIT LOGICAL(L)

      REAL P1(KPDG),P2(KPDG),P3(KPDG),PGAMA(KPDG),PTHETA(KPDG)


!     PROCESSING
!     ---------


      DO J=1,KPDG
        Z=P1(J)-P2(J)
        ZZ=SQRT(Z**2+4*P3(J)**2)
        IF (P3(J).EQ.0.) THEN
          IF (Z.GE.0.) THEN
            PTHETA(J)=0.
          ELSE
            PTHETA(J)=RPI*0.5
          ENDIF
        ELSE
          PTHETA(J)=ATAN((-Z+ZZ)/P3(J)*0.5)
        ENDIF

        ZGAMA=P1(J)+P2(J)+ZZ
        IF (ZGAMA.EQ.0.) THEN
          PGAMA(J)=1.
        ELSE
          PGAMA(J)=MIN(1.,MAX(0.,(P1(J)+P2(J)-ZZ)/ZGAMA))
        ENDIF
      ENDDO
      IF(NSTTYP.EQ.2) THEN

!     Orientation with respect to the model grid

        IPT=0
        DO JJ=1,NDGL
          DO JI=1,NLOEN(JJ)
            IPT=IPT+1
            IF(GNORDM(JI+NSTAGP(JJ)).EQ.0)THEN
              ZPHI=RPI*.5
            ELSE
              ZPHI=-ATAN(GNORDL(JI+NSTAGP(JJ))/GNORDM(JI+NSTAGP(JJ)))
            ENDIF
            PTHETA(IPT)=PTHETA(IPT)+ZPHI
          ENDDO
        ENDDO
      ENDIF
      RETURN
      END SUBROUTINE GANISO
