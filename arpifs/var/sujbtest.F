      SUBROUTINE SUJBTEST(KPRT)


      USE YOMDIM   , ONLY : NFLEV    ,NFLSUR   ,NSMAX    ,NSPEC2   ,
     &            NS3D     ,NS2D
      USE YOMCT0   , ONLY : LMESSP
      USE YOMJG    , ONLY : LJGBAL   ,LSUBFG   ,LBEQLTL  ,LSTABAL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,
     &            SPT      ,SPQ      ,SPO3         ,SPSP
      USE YOMLAP   , ONLY : NASM0

#ifdef DOC
!**** *SUJBTEST* - Test technical correctness of background contraint Jb

!     Purpose. Check the change of variable.
!     --------

!     Interface. CALL SUJBTEST(KPRT)
!     ----------

!     Explicit arguments : KPRT (input) = level of verbosity
!     --------------------

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------
!         Test adjoint identity between CVAR2IN/CVAR2INAD
!         Test invertibility between CVAR2/CVAR2IN
!         Test invertibility between CVAR2AD/CVAR2INAD

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     96-11-14 F.Bouttier : write original
!     97-12-15 E.Holm     : ozone included
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      INTEGER, INTENT(IN) :: KPRT
      REAL ZRAND(NSPEC2)
      REAL  ZX3(NFLSUR,NSPEC2,NS3D), ZX2(NSPEC2,NS2D)
      REAL ZFX3(NFLSUR,NSPEC2,NS3D),ZFX2(NSPEC2,NS2D)
      REAL  ZY3(NFLSUR,NSPEC2,NS3D), ZY2(NSPEC2,NS2D)
      REAL ZFY3(NFLSUR,NSPEC2,NS3D),ZFY2(NSPEC2,NS2D)
!     -----------------------------------------------------------------

!        1. Preliminary checks

      WRITE(NULOUT,*) 'SUJBTEST - Testing Jb components'
      IF ((.NOT.LBEQLTL).AND.(.NOT.LSTABAL)) WRITE(NULOUT,*)
     &  '  Warning : COSJG,CVARBL and COSTRAJG are not tested yet.'
      IF (LJGBAL.AND..NOT.(LSTABAL)) WRITE(NULOUT,*)
     &  '  Warning : the adjoint balance is not tested yet.'
      IF (LMESSP) CALL ABOR1('SUJBTEST cannot do message passing')
      LLSUBFG=LSUBFG
      LSUBFG=.FALSE.

!        2. Create 2 random spectral perturbations

      LOOPXY : DO JXY=1,2
        DO JL=1,NFLEV
          CALL RANDOM_NUMBER(ZRAND)
          SPVOR(JL,:) = 1.-2.*ZRAND(:)
          SPVOR(JL,NASM0(0)) = 0.
          CALL RANDOM_NUMBER(ZRAND)
          SPDIV(JL,:) = 1.-2.*ZRAND(:)
          SPDIV(JL,NASM0(0)) = 0.
          CALL RANDOM_NUMBER(ZRAND)
          SPT  (JL,:) = 1.-2.*ZRAND(:)
          CALL RANDOM_NUMBER(ZRAND)
          SPQ  (JL,:) = 1.-2.*ZRAND(:)
          CALL RANDOM_NUMBER(ZRAND)
          SPO3 (JL,:) = 1.-2.*ZRAND(:)
        ENDDO
        CALL RANDOM_NUMBER(ZRAND)
        SPSP(:) = 1.-2.*ZRAND(:)
        SPA3(:,2:2*NSMAX+2:2,:)=0.
        SPSP(2:2*NSMAX+2:2)=0.
        IF (JXY==1) THEN
          ZX3(:,:,:)=SPA3(:,:,:)
          ZX2(:,:)  =SPA2(:,:)
          WRITE(NULOUT,*) ' Norm of perturbation X :',
     &          SUM(ZX3(:,:,:)*ZX3(:,:,:))+SUM(ZX2(:,1)*ZX2(:,1))
        ELSE
          ZY3(:,:,:)=SPA3(:,:,:)
          ZY2(:,:)  =SPA2(:,:)
          WRITE(NULOUT,*) ' Norm of perturbation Y :',
     &          SUM(ZY3(:,:,:)*ZY3(:,:,:))+SUM(ZY2(:,1)*ZY2(:,1))
        ENDIF
      ENDDO LOOPXY


!        3. Test of the adjoint between CVAR2IN/CVAR2INAD

      WRITE(NULOUT,*) '    Testing adjoint between CVAR2IN/CVAR2INAD'
      SPA3(:,:,:)=ZX3(:,:,:)
      SPA2(:,:)  =ZX2(:,:)
!FB       this tests jgnr only
!FB       call stepo('0AA00XAG0')
      CALL CVAR2IN
      ZFX3(:,:,:)=SPA3(:,:,:)
      ZFX2(:,:)  =SPA2(:,:)
      SPA3(:,:,:)=ZY3(:,:,:)
      SPA2(:,:)  =ZY2(:,:)
!FB      this tests jgnrad only
!FB      call stepoad('0AA00XAG0')
      CALL CVAR2INAD
      ZFY3(:,:,:)=SPA3(:,:,:)
      ZFY2(:,:)  =SPA2(:,:)
      ZS1=SUM(ZFX3(:,:,:)*ZY3(:,:,:))+SUM(ZFX2(:,1)*ZY2(:,1))
      ZS2=SUM(ZX3(:,:,:)*ZFY3(:,:,:))+SUM(ZX2(:,1)*ZFY2(:,1))
      WRITE(NULOUT,*) ' < CVAR2IN.X , Y >   = ',ZS1
      WRITE(NULOUT,*) ' < X , CVAR2INAD Y > = ',ZS2
      ZSM=ABS((ZS1+ZS2)/2.)
      IF (ZSM >TINY(ZSM)) WRITE(NULOUT,*) ' Relative error =',
     &  ABS(ZS2-ZS1)/ZSM/EPSILON(ZSM),' times the real epsilon'
!          this details the scalar product per variable (useful if univariate)
      ZS1V =SUM(ZFX3(:,:,1)*ZY3(:,:,1))
      ZS2V =SUM(ZX3(:,:,1)*ZFY3(:,:,1))
      ZS1D =SUM(ZFX3(:,:,2)*ZY3(:,:,2))
      ZS2D =SUM(ZX3(:,:,2)*ZFY3(:,:,2))
      ZS1T =SUM(ZFX3(:,:,3)*ZY3(:,:,3))
      ZS2T =SUM(ZX3(:,:,3)*ZFY3(:,:,3))
      ZS1Q =SUM(ZFX3(:,:,4)*ZY3(:,:,4))
      ZS2Q =SUM(ZX3(:,:,4)*ZFY3(:,:,4))
      ZS1O3=SUM(ZFX3(:,:,5)*ZY3(:,:,5))
      ZS2O3=SUM(ZX3(:,:,5)*ZFY3(:,:,5))
      ZS1P =SUM(ZFX2(:,1)*ZY2(:,1))
      ZS1P =SUM(ZFX2(:,1)*ZY2(:,1))
      ZS2P =SUM(ZX2(:,1)*ZFY2(:,1))
      IF (KPRT>=1) THEN
        WRITE(NULOUT,*) ' Breakdown per param(useless if multivariate):'
        WRITE(NULOUT,*) '    VOR components : ',ZS1V ,ZS2V
        WRITE(NULOUT,*) '    DIV components : ',ZS1D ,ZS2D
        WRITE(NULOUT,*) '     T  components : ',ZS1T ,ZS2T
        WRITE(NULOUT,*) '     Q  components : ',ZS1Q ,ZS2Q
        WRITE(NULOUT,*) '     O3 components : ',ZS1O3,ZS2O3
        WRITE(NULOUT,*) '     SP components : ',ZS1P ,ZS2P
      ENDIF


!         4. Test of the inverse between CVAR2/CVAR2IN
!            (Hopeless with non-uniform background errors or 
!             with T,ps->P transform !)


      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) '    Testing inverse between CVAR2/CVAR2IN'
      SPA3(:,:,:)=ZX3(:,:,:)
      SPA2(:,:)  =ZX2(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3(.TRUE.)
!FB      CALL CVARU3I(.TRUE.)
      CALL CVAR2
      CALL CVAR2IN
      ZFX3(:,:,:)=SPA3(:,:,:)-ZX3(:,:,:)
      ZFX2(:,:)  =SPA2(:,:)-ZX2(:,:)
      ZS3D=SUM(ZFX3(:,:,:)*ZFX3(:,:,:))
      ZS2D=SUM(ZFX2(:,:)*ZFX2(:,:))
      WRITE(NULOUT,*) ' dist( CVAR2IN.CVAR2.X , X ) = ',ZS3D+ZS2D
      WRITE(NULOUT,*) '  breakdown 3D/2D fields=',ZS3D,ZS2D
      IF (KPRT>=1) THEN
        ZS1V =SUM(ZX3(:,:,1)*ZX3(:,:,1))
        ZS2V =SUM(SPA3(:,:,1)*SPA3(:,:,1))
        ZS1D =SUM(ZX3(:,:,2)*ZX3(:,:,2))
        ZS2D =SUM(SPA3(:,:,2)*SPA3(:,:,2))
        ZS1T =SUM(ZX3(:,:,3)*ZX3(:,:,3))
        ZS2T =SUM(SPA3(:,:,3)*SPA3(:,:,3))
        ZS1Q =SUM(ZX3(:,:,4)*ZX3(:,:,4))
        ZS2Q =SUM(SPA3(:,:,4)*SPA3(:,:,4))
        ZS1O3=SUM(ZX3(:,:,5)*ZX3(:,:,5))
        ZS2O3=SUM(SPA3(:,:,5)*SPA3(:,:,5))
        ZS1P =SUM(ZX2(:,1)*ZX2(:,1))
        ZS2P =SUM(SPA2(:,1)*SPA2(:,1))
        WRITE(NULOUT,*) '  VOR components : ',ZS1V ,ZS2V
        WRITE(NULOUT,*) '  DIV components : ',ZS1D ,ZS2D
        WRITE(NULOUT,*) '   T  components : ',ZS1T ,ZS2T
        WRITE(NULOUT,*) '   Q  components : ',ZS1Q ,ZS2Q
        WRITE(NULOUT,*) '   O3 components : ',ZS1O3,ZS2O3
        WRITE(NULOUT,*) '   SP components : ',ZS1P ,ZS2P
      ENDIF

      WRITE(NULOUT,*) ' '
      SPA3(:,:,:)=ZY3(:,:,:)
      SPA2(:,:)  =ZY2(:,:)
!FB     This tests cvaru3 only
!FB      CALL CVARU3I(.TRUE.)
!FB      CALL CVARU3(.TRUE.)
      CALL CVAR2IN
      CALL CVAR2
      ZFY3(:,:,:)=SPA3(:,:,:)-ZY3(:,:,:)
      ZFY2(:,:)  =SPA2(:,:)-ZY2(:,:)
      ZS3D=SUM(ZFY3(:,:,:)*ZFY3(:,:,:))
      ZS2D=SUM(ZFY2(:,:)*ZFY2(:,:))
      WRITE(NULOUT,*) ' dist( CVAR2.CVAR2IN.Y , Y ) = ',ZS3D+ZS2D
      WRITE(NULOUT,*) '  breakdown 3D/2D fields=',ZS3D,ZS2D
      IF (KPRT>=1) THEN
        ZS1V =SUM(ZY3(:,:,1)*ZY3(:,:,1))
        ZS2V =SUM(SPA3(:,:,1)*SPA3(:,:,1))
        ZS1D =SUM(ZY3(:,:,2)*ZY3(:,:,2))
        ZS2D =SUM(SPA3(:,:,2)*SPA3(:,:,2))
        ZS1T =SUM(ZY3(:,:,3)*ZY3(:,:,3))
        ZS2T =SUM(SPA3(:,:,3)*SPA3(:,:,3))
        ZS1Q =SUM(ZY3(:,:,4)*ZY3(:,:,4))
        ZS2Q =SUM(SPA3(:,:,4)*SPA3(:,:,4))
        ZS1O3=SUM(ZY3(:,:,5)*ZY3(:,:,5))
        ZS2O3=SUM(SPA3(:,:,5)*SPA3(:,:,5))
        ZS1P =SUM(ZY2(:,1)*ZY2(:,1))
        ZS2P =SUM(SPA2(:,1)*SPA2(:,1))
        WRITE(NULOUT,*) '  VOR components : ',ZS1V ,ZS2V
        WRITE(NULOUT,*) '  DIV components : ',ZS1D ,ZS2D
        WRITE(NULOUT,*) '   T  components : ',ZS1T ,ZS2T
        WRITE(NULOUT,*) '   Q  components : ',ZS1Q ,ZS2Q
        WRITE(NULOUT,*) '   O3 components : ',ZS1O3,ZS2O3
        WRITE(NULOUT,*) '   SP components : ',ZS1P ,ZS2P
      ENDIF

!         5. Test of the inverse between CVAR2AD/CVAR2INAD
!            (Hopeless with non-uniform background errors or 
!             with T,ps->P transform !)

      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) '    Testing inverse between CVAR2AD/CVAR2INAD'
      SPA3(:,:,:)=ZX3(:,:,:)
      SPA2(:,:)  =ZX2(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3AD(.TRUE.)
!FB      CALL CVARU3IAD(.TRUE.)
      CALL CVAR2AD
      CALL CVAR2INAD
      ZFX3(:,:,:)=SPA3(:,:,:)-ZX3(:,:,:)
      ZFX2(:,:)  =SPA2(:,:)-ZX2(:,:)
      ZS3D=SUM(ZFX3(:,:,:)*ZFX3(:,:,:))
      ZS2D=SUM(ZFX2(:,:)*ZFX2(:,:))
      WRITE(NULOUT,*) ' dist( CVAR2INAD.CVAR2AD.X , X ) = ',ZS3D+ZS2D
      WRITE(NULOUT,*) '  breakdown 3D/2D fields=',ZS3D,ZS2D
      IF (KPRT>=1) THEN
        ZS1V =SUM(ZX3(:,:,1)*ZX3(:,:,1))
        ZS2V =SUM(SPA3(:,:,1)*SPA3(:,:,1))
        ZS1D =SUM(ZX3(:,:,2)*ZX3(:,:,2))
        ZS2D =SUM(SPA3(:,:,2)*SPA3(:,:,2))
        ZS1T =SUM(ZX3(:,:,3)*ZX3(:,:,3))
        ZS2T =SUM(SPA3(:,:,3)*SPA3(:,:,3))
        ZS1Q =SUM(ZX3(:,:,4)*ZX3(:,:,4))
        ZS2Q =SUM(SPA3(:,:,4)*SPA3(:,:,4))
        ZS1O3=SUM(ZX3(:,:,5)*ZX3(:,:,5))
        ZS2O3=SUM(SPA3(:,:,5)*SPA3(:,:,5))
        ZS1P =SUM(ZX2(:,1)*ZX2(:,1))
        ZS2P =SUM(SPA2(:,1)*SPA2(:,1))
        WRITE(NULOUT,*) '  VOR components : ',ZS1V ,ZS2V
        WRITE(NULOUT,*) '  DIV components : ',ZS1D ,ZS2D
        WRITE(NULOUT,*) '   T  components : ',ZS1T ,ZS2T
        WRITE(NULOUT,*) '   Q  components : ',ZS1Q ,ZS2Q
        WRITE(NULOUT,*) '   O3 components : ',ZS1O3,ZS2O3
        WRITE(NULOUT,*) '   SP components : ',ZS1P ,ZS2P
      ENDIF

      WRITE(NULOUT,*) ' '
      SPA3(:,:,:)=ZY3(:,:,:)
      SPA2(:,:)  =ZY2(:,:)
!FB      This tests cvaru3 only
!FB      CALL CVARU3IAD(.TRUE.)
!FB      CALL CVARU3AD(.TRUE.)
      CALL CVAR2INAD
      CALL CVAR2AD
      ZFY3(:,:,:)=SPA3(:,:,:)-ZY3(:,:,:)
      ZFY2(:,:)  =SPA2(:,:)-ZY2(:,:)
      ZS3D=SUM(ZFY3(:,:,:)*ZFY3(:,:,:))
      ZS2D=SUM(ZFY2(:,:)*ZFY2(:,:))
      WRITE(NULOUT,*) ' dist( CVAR2AD.CVAR2INAD.Y , Y ) = ',ZS3D+ZS2D
      WRITE(NULOUT,*) '  breakdown 3D/2D fields=',ZS3D,ZS2D
      IF (KPRT>=1) THEN
        ZS1V =SUM(ZY3(:,:,1)*ZY3(:,:,1))
        ZS2V =SUM(SPA3(:,:,1)*SPA3(:,:,1))
        ZS1D =SUM(ZY3(:,:,2)*ZY3(:,:,2))
        ZS2D =SUM(SPA3(:,:,2)*SPA3(:,:,2))
        ZS1T =SUM(ZY3(:,:,3)*ZY3(:,:,3))
        ZS2T =SUM(SPA3(:,:,3)*SPA3(:,:,3))
        ZS1Q =SUM(ZY3(:,:,4)*ZY3(:,:,4))
        ZS2Q =SUM(SPA3(:,:,4)*SPA3(:,:,4))
        ZS1O3=SUM(ZY3(:,:,5)*ZY3(:,:,5))
        ZS2O3=SUM(SPA3(:,:,5)*SPA3(:,:,5))
        ZS1P =SUM(ZY2(:,1)*ZY2(:,1))
        ZS2P =SUM(SPA2(:,1)*SPA2(:,1))
        WRITE(NULOUT,*) '  VOR components : ',ZS1V ,ZS2V
        WRITE(NULOUT,*) '  DIV components : ',ZS1D ,ZS2D
        WRITE(NULOUT,*) '   T  components : ',ZS1T ,ZS2T
        WRITE(NULOUT,*) '   Q  components : ',ZS1Q ,ZS2Q
        WRITE(NULOUT,*) '   O3 components : ',ZS1O3,ZS2O3
        WRITE(NULOUT,*) '   SP components : ',ZS1P ,ZS2P
      ENDIF


      LSUBFG=LLSUBFG
!       Stop here because SPA3/2 may now be unsuitable for the subsequent job
      WRITE(NULOUT,*) 'End of testing, bye.'
      STOP

      RETURN
      END SUBROUTINE SUJBTEST
