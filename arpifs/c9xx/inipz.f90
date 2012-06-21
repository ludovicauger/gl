      SUBROUTINE INIPZ(POCE,PSPCM,KPDG)

!**** *INIPZ*

!     PURPOSE.
!     --------

!       Calculates the weights of the grid points

!**   INTERFACE.
!     ----------

!     *CALL* *INIPZ*(POCE,PSPCM,KPDG)

!       *KPDG*        - Number of grid points
!       *POCE*        - Fraction of ocean
!       *PSPCM*       - Threshold used to define ocean on the gaussian grid

!     METHOD.
!     -------

!       The weights are the ratio of the local dilatation factor over a sphere
!     with an enhanced stretching factor by the local dilatation factor over the
!     working sphere. The new stretching factor is calculated so that the weight
!     at the pole of interest is *FACE*.
!       The weights are increased over the oceans.
!       This routine works for the Operational Model (*OM*) or for the Climate
!     Version (*CV*).

!     EXTERNALS.
!     ----------

!           TRACARE
!           TRARECA

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.

! Modified by Y.Bouteloup 08/93 (New cost function)
! Modified by R. EL Khatib : 94-03-08 comdecks YOMCLA and PTRSPOR
! Modified by P. Le Moigne : 95-01-18 (New cost function)
! Modified by Y. Bouteloup : 95-08-16 (Bug correction and tuning  ...
!                            IF LNEWORO .AND..NOT. LELAM)
! Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout


      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE PTRSPOR  , ONLY : XREV     ,XPDS
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,RSTRET
      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCST   , ONLY : RPI
      USE YOMCLA   , ONLY : FACE     ,QMAX     ,QMIN     ,HMIN     ,
     &            XINCOC   ,LNEWORO  ,LNEWORO2
      USE YOMCT0   , ONLY : LELAM

      IMPLICIT LOGICAL(L)

      REAL ZSLAC(NDLON),ZSLOC(NDLON),ZCLOC(NDLON)
      REAL ZSLAR(NDLON),ZSLOR(NDLON),ZCLOR(NDLON)
      REAL ZRMUP2(NDLON)
      REAL ZLAMBDA

      REAL POCE(KPDG)

!     ------------------------------------------------------------------

!*    1. SET INITIAL VALUES.
!        -------------------

      ZPIS2 = RPI/2.
      ZDEUPI = 2.*RPI
      ZFACDN =FACDI*SQRT(FACE)
      ZC12M1 =ZFACDN*ZFACDN - 1.
      ZC12P1 =ZFACDN*ZFACDN + 1.
      ZC22M1 =FACDI*FACDI - 1.
      ZC22P1 =FACDI*FACDI + 1.

      IF (.NOT.LNEWORO.AND..NOT.LNEWORO2) THEN

!     ------------------------------------------------------------------

!*    2. CALCULATION OF THE LOCAL DILATATION FACTOR.
!        -------------------------------------------

        DO JK=1,NDGL
          DO JI=1,NLOEN(JK)
            ZLAMBDA = (ZDEUPI/REAL(NLOEN(JK))) * REAL(JI-1)
            ZSLAC(JI) = RMU(JK)
            ZCLOC(JI) = COS(ZLAMBDA)
            ZSLOC(JI) = SIN(ZLAMBDA)
            ZRMUP2(JI) = - SIN(ZPIS2 - ASIN(RMU(JK))) * ZCLOC(JI)
          ENDDO
          CALL TRACARE(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,NLOEN(JK)
     &     ,SLAPO,GLAPO,SLOPO,GLOPO,FACDI,NPOTYP)
          CALL TRARECA(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,NLOEN(JK)
     &     ,SLAPO,GLAPO,SLOPO,GLOPO,ZFACDN,NPOTYP)
          DO JI=1,NLOEN(JK)
            ZRMUP1 = - SIN(ZPIS2 - ASIN(ZSLAC(JI))) * ZCLOC(JI)
            ZFPRIM1 = ((ZC12P1 + ZC12M1*ZRMUP1)*0.5/ZFACDN)**2
            ZFPRIM2 = ((ZC22P1 + ZC22M1*ZRMUP2(JI))*0.5/FACDI)**2
            XPDS(JI+NSTAGP(JK)) = ZFPRIM1 / ZFPRIM2
          ENDDO
        ENDDO

!     ------------------------------------------------------------------

!*    3. INCREASE OF THE WEIGHTS OVER OCEANS.
!        ------------------------------------

        ZINCOC=XINCOC
        INDIK=0
        DO JK=1,NDGL
          DO JI=1,NLOEN(JK)
            INDIC=INDIK+JI
            IF (POCE(INDIC).GT.PSPCM) THEN
              XPDS(JI+NSTAGP(JK)) = ZINCOC*XPDS(JI+NSTAGP(JK))
            ENDIF   
          ENDDO
          INDIK=INDIK+NLOEN(JK)
        ENDDO

!     ------------------------------------------------------------------

!*    4  NEW COST FUNCTIONS.
!        -------------------
      ELSEIF ( LNEWORO.AND..NOT.LNEWORO2 ) THEN
        ZC2P1=RSTRET*RSTRET+1.
        ZC2M1=RSTRET*RSTRET-1.
        ZC2  = ZC2M1/ZC2P1
        DO JK=1,NDGL
          IF (LELAM) THEN
            ZFAK=1.
          ELSE
            ZMU=(RMU(JK)-1.)/(ZC2P1+RMU(JK)*ZC2M1)
            ZFAK=1.+ZC2*ZMU
          ENDIF
          DO JI=1,NLOEN(JK)
            XPDS(JI+NSTAGP(JK))=QMIN +(QMAX-QMIN)*ZFAK
     &       *EXP(-ABS(XREV(JI+NSTAGP(JK)))/HMIN)
          ENDDO
        ENDDO
      ELSEIF ( LNEWORO2.AND..NOT.LNEWORO ) THEN
        ZC2=(RSTRET*RSTRET-1.)/(RSTRET*RSTRET+1.)
        DO JK=1,NDGL
          IF (LELAM) THEN
            ZFAK=1.
          ELSE
            ZFAK=1.+ZC2*((RMU(JK)-1)/2.)
          ENDIF
          DO JI=1,NLOEN(JK)
            XPDS(JI+NSTAGP(JK)) = 1.+(XINCOC-1.)*ZFAK
     &       *EXP(-ABS(XREV(JI+NSTAGP(JK)))/HMIN)
          ENDDO
        ENDDO
      ENDIF
      RETURN
      END SUBROUTINE INIPZ
