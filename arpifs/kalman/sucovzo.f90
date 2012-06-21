      SUBROUTINE SUCOVZO(PATSPE)

!**** *SUCOVZO*  - Setup error matrix with correl model and zonal stderr

!     Purpose.
!     --------
!           Initialize the Kalman filter

!**   Interface.
!     ----------
!        *CALL* *SUCOVZO(PATSPE)

!        Explicit arguments :
!        --------------------
!        Input : PATSPE coefficient to compensate for spectral attenuation
!                      of correlation model at the origin

!        Implicit arguments :
!        --------------------
!        Input : parameters in common YOMKAL for height zonal profile :
!                 ERRZNOR,ERRZSOU,ERRTROP,ERREQUA,ERREDEQ
!                 RADINIT for correlation model
!        Output : matrix RCOVK (YOMCVA)

!     Method.
!     -------
!       Initialize variance, influence radius as functions of latitude
!       Compute gaussian correlation for Psi for one longitude
!       Expand into full matrix
!       Convert into spectral space using REESPESM
!       Convert into vorticity using Laplacian

!     Externals.
!     ----------
!       COVANG,COVRESP

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-09 Francois Bouttier after Emeraude analysis
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NDLSM    ,NSMAX    ,
     &            NSEFRE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,RCOVK
      USE YOMKAL   , ONLY : RADINIT  ,ERRZNOR  ,ERRZSOU  ,ERRTROP  ,
     &            ERREQUA  ,ERREDEQ
      USE YOMLAP   , ONLY : NASN0    ,RLAPDI
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA       ,RG
      USE YOMGC    , ONLY : GEMU     ,GELAT
      USE YOMGEM   , ONLY : NSTAGP

      IMPLICIT LOGICAL(L)
      REAL ZSPHI(NDGL),ZCOR(NDLON,NDGL,NDGL)
      REAL ZPDG(NDLON,NDGL,NDLON,NDGL)
      REAL ZPHYS(0:NDLSM,1,NDGL)
!     ------------------------------------------------------------------

!*    1. Initializations of the height error profile
!        -------------------------------------------

      DO J1=1,NDGL
        ZLA=GELAT(1+NSTAGP(J1))*180./RPI
!       constant sigz500 outside tropics
        IF (ZLA.LE.-ERRTROP) ZSPHI(J1)=ERRZSOU
        IF (ZLA.GE.ERRTROP) ZSPHI(J1)=ERRZNOR
!       smooth link between hemispheres
        IF (ABS(ZLA).LT.ERRTROP) THEN
          ZSPHI(J1)=ERRZSOU+(ZLA+ERRTROP)/(2.*ERRTROP)*(ERRZNOR-ERRZSOU)
        ENDIF
!       reduction near the equator
        IF (ABS(ZLA).LT.ERRTROP) THEN
          ZSPHI(J1)=ZSPHI(J1)*(ERREDEQ
     &     +(1.-ERREDEQ)*MAX(ABS(ZLA)-ERREQUA,0.)/(ERRTROP-ERREQUA))
        ENDIF
      ENDDO
      WRITE(NULOUT,*) 'analytic z-profile on input for each Gauss lat :'
      WRITE(NULOUT,111) (ZSPHI(JJ),JJ=1,NDGL)
111   FORMAT(7(1X,G9.3))
!     ------------------------------------------------------------------

!*    2. Convert into Psi500 using g and modified Coriolis factor
!        --------------------------------------------------------

      DO J1=1,NDGL
        ZF=2*ROMEGA*MAX(ABS(GEMU(1+NSTAGP(J1))),.5)
        ZSPHI(J1)=ZSPHI(J1)*RG/ZF
      ENDDO
!     ------------------------------------------------------------------

!*    3. Build correlation matrix for one longitude
!        ------------------------------------------

      DO JLON=1,NDLON
        DO JGL1=1,NDGL
          DO JGL2=1,NDGL
            CALL COVANG(1,JGL1,JLON,JGL2,ZCOSA)
            ZDIST=RA*ACOS(ZCOSA)
            ZCOR(JLON,JGL1,JGL2)=EXP(-(ZDIST*ZDIST)/(2.*RADINIT*
     &       RADINIT))
          ENDDO
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*    4. Expand into gridpoint correlation matrix
!        ----------------------------------------

      DO JLON1=1,NDLON
        DO JGL1=1,NDGL
          DO JLON2=1,NDLON
            DO JGL2=1,NDGL
              ZPDG(JLON1,JGL1,JLON2,JGL2)=
     &         ZCOR(IABS(JLON1-JLON2)+1,JGL1,JGL2)*ZSPHI(JGL1)*
     &  ZSPHI(JGL2)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*    5. Convert gdpt psi into spectral vorticity
!        ----------------------------------------



!        5.1 Into spectral space

      CALL COVRESP(ZPDG)

!        5.2 Into vorticity

      DO JN=0,NSMAX
        DO JM=-JN,JN
          DO JJ=1,NSEFRE
            RCOVK(NASN0(JN)+JM,JJ)=RCOVK(NASN0(JN)+JM,JJ)*RLAPDI(JN)
            RCOVK(JJ,NASN0(JN)+JM)=RCOVK(JJ,NASN0(JN)+JM)*RLAPDI(JN)
          ENDDO
        ENDDO
      ENDDO

!        5.3 Compress the numerical dynamics & correct spectral damping

      DO J1=1,NVADIM
        DO J2=1,NVADIM
          IF (ABS(RCOVK(J1,J2))*1000..LT.ABS(RCOVK(J1,J1))) THEN
            RCOVK(J1,J2)=0.
          ENDIF
          RCOVK(J1,J2)=RCOVK(J1,J2)/PATSPE
        ENDDO
      ENDDO

      WRITE(NULOUT,*) 'RCOVK has been set up as vorticity covariance'
      RETURN
      END SUBROUTINE SUCOVZO
