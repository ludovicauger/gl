      SUBROUTINE EGANISO(KPDG,P1,P2,P3,PGAMA,PTHETA)

!     PURPOSE
!     -------

!     This routine calculates the anisotropy coefficient and direction of the
!     principal axis of topography in final grid square,which are used in
!     parametrisation of the gravity wave drag.

!**   INTERFACE

!     CALL EGANISO(KPDG,P1,P2,P3,PGAMA,PTHETA)

!         KPDG-Number of points of final grid
!         P1,P2,P3-Input field with the components of topographic gradient
!                 correlation tensor
!         PGAMA-Output field-the anisotropy coefficient of orography in final
!               grid square(square value)
!         PTHETA-Output field-angle from x-axis to the principal axis of oro-
!                graphy in final grid square(radians)


!     METHOD
!     ------

!     Using the total topographic gradient correlation tensor(its eigen
!     values and eigen vectors )  the anisotropy coefficient and the direction
!     of principal axis of topography are calculated .
!     When the tensor is isotropic, the anisotropy is 1 and the direction is 0.

!     EXTERNAL
!     --------

!     NONE

!     AUTHORS
!     -------

!     E. Cordoneanu and M. Deque 92-02-15

!     MODIFICATION
!     ------------
!     E. Cordo 92-04-01:the final grid is ALADIN's grid
!     Modified 95-06-04  F90-LD
!     E. Cordo 96-12-10: concerning ZSECUR in PTHETA and sign of P3
!                        (GTOPT suplies -P3 in case of Aladin)
!     --------------------------------------------------------- 


      USE YOMCST   , ONLY : RPI
      USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMGC    , ONLY : GNORDL   ,GNORDM

      REAL P1(KPDG),P2(KPDG),P3(KPDG),PGAMA(KPDG),PTHETA(KPDG)


!  1. PROCESSING
!  ------------



      ZSECUR=1.E-15

      DO J=1,KPDG
        P3(J)=-P3(J)
        Z=P1(J)-P2(J)
        ZZ=SQRT(Z**2+4*P3(J)**2)
        IF (P3(J).EQ.0.) THEN
          IF (Z.GE.0.) THEN
            PTHETA(J)=0.
          ELSE
            PTHETA(J)=RPI*0.5
          ENDIF
        ELSE
          ZP3=SIGN(1.,P3(J))*MAX(ZSECUR,ABS(P3(J)))
          PTHETA(J)=ATAN((-Z+ZZ)/ZP3*0.5)
        ENDIF

        ZGAMA=P1(J)+P2(J)+ZZ
        IF (ZGAMA.EQ.0.) THEN
          PGAMA(J)=1.
        ELSE
          PGAMA(J)=MIN(1.,MAX(0.,(P1(J)+P2(J)-ZZ)/
     &     MAX(ZSECUR, ZGAMA)))
        ENDIF
      ENDDO

!   * Orientation with respect to the model grid

      IPT=0
      DO JJ=NDGUN,NDGUX
        DO JI=NDLUN,NDLUX
          IPT=IPT+1
          IF(GNORDM(JI+NSTAGP(JJ)).EQ.0)THEN
            ZPHI=RPI*.5
          ELSE
            ZPHI=-ATAN(GNORDL(JI+NSTAGP(JJ))/GNORDM(JI+NSTAGP(JJ)))
          ENDIF
          PTHETA(IPT)=PTHETA(IPT)+ZPHI

        ENDDO
      ENDDO
      RETURN
      END SUBROUTINE EGANISO
