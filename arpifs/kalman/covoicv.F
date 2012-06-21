      SUBROUTINE COVOICV(POI,PCVA,LDSAFE)

!**** *COVOICV*  - Convert a vector from OI to control var space

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVOICV(POI,PCVA,LDSAFE)

!     Explicit arguments :
!     --------------------
!        Input : POI(NDLON*NDGL) z500 gdpt field
!                LDSAFE = logical switch for safe transform
!       Output : PCVA(NVADIM) spectral vorticity

!     Implicit arguments :
!     --------------------
!        analysis space -> control variable space change method

!     Method.
!     -------
!        Dependent on the definition of the analysis and of the model
!        Here : z500 gdpt -> z500 spectral -> spectral vorticity
!               assuming there is no height gradient near the equator
!               LDSAFE=.F. -> BALADIN exact but ill-conditioned near
!                                     the equator
!               LDSAFE=.T. -> Bounded linear laplacian
!                             zeta=RLAPDI.REESPE.RG/ZF.Z500
!               (beware of BALADIN ill-conditioning otherwise !)
!        Should look like something like FTDIR+LTDIR+CAIN in a
!        complicated model

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-01-19 Francois Bouttier
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZPDG layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSEFRE   ,
     &            NSPEC2
      USE YOMLAP   , ONLY : NSPINDX  ,RLAPDI
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMGC    , ONLY : RCORI
      USE YOMCST   , ONLY : ROMEGA   ,RG
      USE YOMCVA   , ONLY : NVADIM

      IMPLICIT LOGICAL(L)
      REAL ZPDG(NBDYSZ),ZPHI(NSPEC2),ZSPEC(NSPEC2)
      REAL ZPHII(NSEFRE)
      REAL POI(NDLON*NDGL),PCVA(NVADIM)

!*    1. Recovery of z500 gridpoint field
!        --------------------------------

      DO JLON=1,NDLON
        DO JGL=1,NDGL
          IND=(JLON-1)*NDGL+JGL
          ZPDG(JLON+NSTAGP(JGL))=POI(IND)
        ENDDO
      ENDDO

!*    2. Conversion
!        ----------

      IF(LDSAFE) THEN

!        2.1 Approximate but safe method

!       minimum Coriolis factor value
        ZFLIM=2.*ROMEGA*0.2
        DO JGL=1,NDGL
          ZF=RCORI(1+NSTAGP(JGL)+1)
          IF((ABS(ZF).LT.ZFLIM).AND.(ZF.GE.0.)) ZF=ZFLIM
          IF((ABS(ZF).LT.ZFLIM).AND.(ZF.LT.0.)) ZF=-ZFLIM
          DO JLON=1,NDLON
            ZPDG(JLON+NSTAGP(JGL))=RG/ZF*ZPDG(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
        CALL REESPESM(1,1,ZSPEC,ZPDG)

!       2.15 Reorder from model state form to control state form, and scale

        III=0
        DO JN=0,NSMAX
          DO JM=-JN,JN
            III=III+1
            PCVA(III)=ZSPEC(NSPINDX(III))*RLAPDI(JN)
          ENDDO
        ENDDO
      ELSE

!        2.2 Exact but dangerous !

        CALL REESPESM(1,1,ZPHI,ZPDG)
        DO JSP=1,NSEFRE
          ZPHII(JSP)=ZPHI(NSPINDX(JSP))
        ENDDO
        CALL BALADIN(ZPHII,PCVA)
      ENDIF

      RETURN
      END SUBROUTINE COVOICV
