      SUBROUTINE COVOICO(KLON,KGL,KNOBS,POBLON,POBLAT,KOBVNM,POBOB,PXOB)

!**** *COVOICO*  - Parameterization of guess covariances for OI analysis

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVOICO(KLON,KGL,KNOBS,POBLON,POBLAT,KOBVNM,POBOB,PXOB)

!     Explicit arguments :
!     --------------------
!        input: KLON,KGL grid coordinates of point X to analyze
!               KNOBS number of selected obs for that point
!               POBLON(NOBPAC),POBLAT(NOBPAC),KOBVNM(NOBPAC) =
!                 lon,lat and type of these obs (same order as in VKAH)
!        output: POBOB(NOBPAC),PXOB(NOBPAC) obs-obs and X-obs guess
!                 covariances given by parameterizations

!     Implicit arguments :
!     --------------------
!        input : first-guess parameterization of correlations
!                and of z500 stddev ( in code, like in SUCOVZO)

!     Method.
!     -------
!        1. Initializations : guess-field error parameterization
!           All is designed to analyse z field with z, U or V obs
!        2. fill POBOB and PXOB with analytic correlations (see code)
!        3. multiply by externally specified stddevs

!     Externals.
!     ----------
!        COVOICR to compute each correlation

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-01-12 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMCVA   , ONLY : NOBPAC
      USE YOMKAL   , ONLY : ERRZNOR  ,ERRZSOU  ,ERRTROP  ,ERREQUA  ,
     &            LOICO
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMANCS  , ONLY : RDEGREES

      IMPLICIT LOGICAL(L)
      INTEGER KLON,KGL,KNOBS,KOBVNM(NOBPAC)
      REAL POBLON(NOBPAC),POBLAT(NOBPAC)
      REAL POBOB(NOBPAC,NOBPAC),PXOB(NOBPAC)
      REAL ZGUES(0:18)

!*    1. Initializations
!        ---------------

!      coordinates of the analysis point
      ZLOX=GELAM(KLON+NSTAGP(KGL))
      ZLAX=GELAT(KLON+NSTAGP(KGL))
!      parameters for the correlation model :
!      RADINIT in NAMKAL = influence radius of streamfunction

!      parameters for the stddev model :
!      'former analysis' zonal z500 field analytic like SUCOVZO
!      built each 10 degrees
      DO J1=0,18
        ZLA=10.*REAL(J1)-90.
!       constant sigz500 outside tropics
        IF (ZLA.LE.-ERRTROP) ZGUES(J1)=ERRZSOU
        IF (ZLA.GE.ERRTROP) ZGUES(J1)=ERRZNOR
!       smooth link between hemispheres
        IF (ABS(ZLA).LT.ERRTROP) THEN
          ZGUES(J1)=ERRZSOU+(ZLA+ERRTROP)/(2.*ERRTROP)*(ERRZNOR-ERRZSOU)
        ENDIF
!       reduction to 0 near the equator (unlike SUCOVZO)
        IF (ABS(ZLA).LT.ERRTROP) ZGUES(J1)=
     &   ZGUES(J1)*MAX(0.,(ABS(ZLA)-ERREQUA)/(ERRTROP-ERREQUA))
      ENDDO

!       amplification factor of analysis error for 12h prediction
      ZAMPLI=1.5
!      Compute guess-field z500 stdev
      DO J1=0,18
        ZGUES(J1)=ZGUES(J1)*ZAMPLI
      ENDDO

      IF(LOICO)THEN
        WRITE(NULOUT,*) 'analytic z-profile for guess each 10 deg lat :'
        WRITE(NULOUT,113) (ZGUES(JJ),JJ=0,18)
113     FORMAT(7(1X,G9.3))
      ENDIF

!*    2. Compute useful correlations
!        ---------------------------


!        2.1 Inits for cleanliness

      DO JJ=1,NOBPAC
        DO JK=1,NOBPAC
          POBOB(JJ,JK)=0.
        ENDDO
        PXOB(JJ)=0.
      ENDDO

!        2.2 Correlations (obs,obs)

      IF(LOICO)THEN
        write(nulout,*) ' '
        write(nulout,*) ' cov (obs,obs) :'
      ENDIF
      DO JJ=1,KNOBS
        DO JK=JJ,KNOBS
          ZLO1=POBLON(JJ)
          ZLA1=POBLAT(JJ)
          ITY1=KOBVNM(JJ)
          ZLO2=POBLON(JK)
          ZLA2=POBLAT(JK)
          ITY2=KOBVNM(JK)
          IF(LOICO)WRITE(NULOUT,*) 'cov between obs nos ',JJ,' and ',JK
!       compute covariance between obs no.JJ and JK except sigma-z
          CALL COVOICR(ZLO1,ZLA1,ITY1,ZLO2,ZLA2,ITY2,ZCOV)
          POBOB(JK,JJ)=ZCOV
          POBOB(JJ,JK)=ZCOV

        ENDDO
      ENDDO

!        2.3 Correlations (X,obs)

      IF(LOICO) THEN
        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) ' cov (X,obs):'
      ENDIF
      DO JJ=1,KNOBS
!       We are analyzing the z field only
        ITYX=1
        ZLO2=POBLON(JJ)
        ZLA2=POBLAT(JJ)
        ITY2=KOBVNM(JJ)
        IF(LOICO)WRITE(NULOUT,*) 'covariances between X and obs no.',jj
!       compute covariance between X and obs no.JJ except sigma-z
        CALL COVOICR(ZLOX,ZLAX,ITYX,ZLO2,ZLA2,ITY2,ZCOV)
        PXOB(JJ)=ZCOV
      ENDDO

!*    3. Compute useful stddevs

!      z500 stddev model at obs locations
      DO JJ=1,KNOBS
        ZLA=POBLAT(JJ)
        INDLAT=INT(ZLA*RDEGREES/10.+9.)
        ZCOEF=ZLA*RDEGREES/10.+9.-REAL(INDLAT)
        ZSTDOB=ZGUES(INDLAT)+(ZGUES(INDLAT+1)-ZGUES(INDLAT))*ZCOEF
        IF(LOICO)WRITE(NULOUT,*) 'stdev obs no.',JJ,' zla=',RDEGREES*
     &   ZLA,
     &   ' indlat=',INDLAT,' coef=',ZCOEF,' zstdob=',ZSTDOB
        DO JK=1,KNOBS
          POBOB(JJ,JK)=POBOB(JJ,JK)*ZSTDOB
          POBOB(JK,JJ)=POBOB(JK,JJ)*ZSTDOB
        ENDDO
        PXOB(JJ)=PXOB(JJ)*ZSTDOB
      ENDDO
!      stdev at X location
      INDLAT=INT(ZLAX*RDEGREES/10.+9.)
      ZCOEF=ZLAX*RDEGREES/10.+9.-REAL(INDLAT)
      ZSTDX=ZGUES(INDLAT)+(ZGUES(INDLAT+1)-ZGUES(INDLAT))*ZCOEF
      IF(LOICO)WRITE(NULOUT,*) 'stdev X : lat=',RDEGREES*ZLAX,
     & ' indlat=',INDLAT,' coef=',ZCOEF,' zstx=',ZSTDX
      DO JJ=1,KNOBS
        PXOB(JJ)=PXOB(JJ)*ZSTDX
      ENDDO

      IF(LOICO)WRITE(NULOUT,*) ' '
      RETURN
      END SUBROUTINE COVOICO
