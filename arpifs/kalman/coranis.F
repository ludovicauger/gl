      SUBROUTINE CORANIS(PDG,POBL,PANG)

!**** *CORANIS*  - Compute the anisotropy parameters of correlation fields

!     Purpose.
!     --------
!           Global characterization of the correlations

!**   Interface.
!     ----------
!        *CALL* *CORANIS(PDG:input,POBL,PANG:output)

!     Explicit arguments :
!     --------------------
!        PDG(NDLON,NDGL,NDLON,NDGL) correlation matrix
!        POBL(NDLON,NDGL) output oblateness mapping
!        PANG(NDLON,NDGL) output preferred direction mapping

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       Anisotropy is the flatness of the correlation structure.
!       We want it to be a measure of the ratio between the
!       influence radii in the direction where they are max
!       and minimum. For each origin point M are computed
!       the axis of maximum and minimum  inertia for the field
!       cor(M,P). This is done by analytic diagonalization of the
!       spatial covariance matrix of that field :
!        ( a b )    ( Vxx Vxy )
!        ( b c )  = ( Vxy Vyy )
!       A local euclidian structure is built following COREX.
!       the square root of the ratio between the inertias yields
!       the flatness, i.e. the rate for the affinity transform
!       on the field which would make its inertia isotropic.
!       the direction of flatness is the azimuth (zero northward,
!       increasing clockwise) of the biggest inertia axis.
!       The integrals are approximately computed on the sphere
!       by summation over the grid area elements (cheaper than REESPESM)


!     Externals.
!     ----------
!        COVANG

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 91-11-22 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMGEM   , ONLY : NSTAGP

      IMPLICIT LOGICAL(L)
      REAL PDG(NDLON,NDGL,NDLON,NDGL),POBL(NDLON,NDGL),PANG(NDLON,NDGL)
      REAL ZTRAX(NDLON,NDGL),ZTRAY(NDLON,NDGL)
      REAL ZTRAX2(NDLON,NDGL),ZTRAY2(NDLON,NDGL)
      REAL ZTRAXY(NDLON,NDGL),ZTRAM(NDLON,NDGL)
!     ------------------------------------------------------------------

!*    1. Computations.
!        -------------

      WRITE(NULOUT,*)'Computing oblateness (>1)'
      WRITE(NULOUT,*)'and azimuth (-90 to +90, clockwise)'
      DO J1=1,NDLON
        DO J2=1,NDGL

!       1.1 Compute first and second order moments of the correl fields

!       for given point M, compute the vector U
!       of tangent plane at M, of length d(M,P) and same direction
!       as projection of OP on tangent plane (null if M and P
!       are antipodic or superposed)
          ZLOM=GELAM(J1+NSTAGP(1))
          ZLAM=GELAT(1+NSTAGP(J2))
          ZCLOM=COS(ZLOM)
          ZSLOM=SIN(ZLOM)
          ZCLAM=COS(ZLAM)
          ZSLAM=SIN(ZLAM)
          DO J3=1,NDLON
            DO J4=1,NDGL

!          1.1.1 Build directionnal vector relative to M

              CALL COVANG(J1,J2,J3,J4,ZCOSA)
              ZLOP=GELAM(J3+NSTAGP(1))
              ZLAP=GELAT(1+NSTAGP(J4))
              ZCLOP=COS(ZLOP)
              ZSLOP=SIN(ZLOP)
              ZCLAP=COS(ZLAP)
              ZSLAP=SIN(ZLAP)
!         norm of projection MP' of MP on tangent plane
              ZSINA=SQRT(1-ZCOSA*ZCOSA)
!         coordinates of MP' in cartesian framework
              ZXMP=ZCLAP*ZCLOP-ZCOSA*ZCLAM*ZCLOM
              ZYMP=ZCLAP*ZSLOP-ZCOSA*ZCLAM*ZSLOM
              ZZMP=ZSLAP-ZCOSA*ZSLAM

!          1.1.2 Normalize vector to yield distance MP on sphere

!       yield vector U in meters
              IF (ABS(ZSINA).GT.1.E-29) THEN
                ZNORM=RA*ACOS(ZCOSA)/ZSINA
              ELSE
!           avoid out of range argument for ACOS or division by zero
                ZNORM=0.
              ENDIF
              ZXMP=ZXMP*ZNORM
              ZYMP=ZYMP*ZNORM
              ZZMP=ZZMP*ZNORM

!          1.1.3 projection on local frame (east,north)

              ZXX=-ZSLOM*ZXMP+ZCLOM*ZYMP
              ZYY=-ZCLOM*ZSLAM*ZXMP-ZSLOM*ZSLAM*ZYMP+ZCLAM*ZZMP

!          1.1.4 define integrands relative to point M

!cc      ZBU=ABS(PDG(J1,J2,J3,J4))
              zddis=ra*acos(zcosa)/3000000.
              zbu=max(0.,pdg(j1,j2,j3,j4))*exp(-zddis*zddis/2.)
              ZTRAM(J3,J4)=ZBU
              ZTRAX(J3,J4)=ZXX*ZBU
              ZTRAY(J3,J4)=ZYY*ZBU
              ZTRAX2(J3,J4)=ZXX*ZXX*ZBU
              ZTRAY2(J3,J4)=ZYY*ZYY*ZBU
              ZTRAXY(J3,J4)=ZXX*ZYY*ZBU
            ENDDO
          ENDDO

!       1.2 Integrate the moments to define the inertia matrix

!     compute mean fields as first spectral component so that
!     spherical geometry weighting is introduced in the integral
!     result is first and second moments for corr field
          CALL COVMEAN(ZTRAM,ZM)
          CALL COVMEAN(ZTRAX,ZX)
          CALL COVMEAN(ZTRAY,ZY)
          CALL COVMEAN(ZTRAX2,ZX2)
          CALL COVMEAN(ZTRAY2,ZY2)
          CALL COVMEAN(ZTRAXY,ZXY)
          ZXG=ZX/ZM
          ZYG=ZY/ZM
          ZEXC=SQRT(ZXG*ZXG+ZYG*ZYG)
          ZVXX=ZX2/ZM-ZXG*ZXG
          ZVYY=ZY2/ZM-ZYG*ZYG
          ZVXY=ZXY/ZM-ZXG*ZYG
          ZA=ZVXX
          ZB=ZVXY
          ZC=ZVYY

!*       2.2 Analytic eigencomputations : flatness & direction

!       should be positive definite !
          IF (ABS(ZA)<TINY(ZA)) ZA=1000.*TINY(ZA)
          IF (ABS(ZB)<TINY(ZA)) ZB=1000.*TINY(ZA)
!       square root of discriminant of characteristic polynomial
          ZD=(ZA-ZC)*(ZA-ZC)+4.*ZB*ZB
          IF (ZD<TINY(ZD)) ZD=1000.*TINY(ZA)
          ZD=SQRT(ZD)
!       eigenvalues
          ZBIG=.5*(ZA+ZC+ZD)
          ZSMA=.5*(ZA+ZC-ZD)
!       flatness2 = largest eigenvalue / smallest
          ZFLAT=SQRT(ABS(ZBIG/ZSMA)+TINY(ZBIG))
!       azimuth of largest eigenvector (degrees)
          IF (ABS((ZA-ZBIG)/ZB).LT.1.E-20) THEN
            ZAZI=90.
          ELSE
            ZAZI=-ATAN(ZB/(ZA-ZBIG))*180./RPI
          ENDIF

!       2.3 Store anisotropy and direction at M in fields

          POBL(J1,J2)=ZFLAT
          PANG(J1,J2)=ZAZI
        ENDDO
      ENDDO
!      ouf
      WRITE(NULOUT,*) 'SUBROUTINE CORANIS COMPLETED.'

      RETURN
      END SUBROUTINE CORANIS
