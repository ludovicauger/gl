      SUBROUTINE ECOSJR

!**** *ECOSJR*  - COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *ECOSJR

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!         Liviu DRAGULANESCU  (based on COSJR of Arpege)

!     Modifications.
!     --------------

!                   Original : 97-05-08
!       Modified M.Janiskova : 97-06-24 Adapted for message passing
!       Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!       Modified : 98-11-19 C.F.+C.S.+M.S. add missing SP5VB and SP7VB
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFLEVL   ,NF3D     ,NFD2D    ,
     &            NMSMAX   ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
      USE YOMLUN   , ONLY : NULOUT   ,NFSPT0
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
      USE YOMCST   , ONLY : RCPD
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPT      ,SPQ      ,SP5T     ,
     &            SP5Q     ,SP7T     ,SP7Q     ,SPSP     ,SP5SP    ,
     &            SP7SP
      USE YEMSP    , ONLY : SPUB     ,SPVB     ,SP5UB    ,SP7UB    ,
     &            SP5VB    ,SP7VB
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPL4M   ,RLEPINM  ,NESM0    ,NPME
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,LNORT0   ,LWRIFI
      USE YOMOP    , ONLY : CFNPT0
      USE YOMLCZ   , ONLY : LOCNORM
      USE YOMMP    , ONLY : NPSP
      USE YEMCOSJR , ONLY : FUVB

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
      CHARACTER*16 CLSPT0,CLAR1*5
      REAL ZFSPALT(NFLEVL,NF3D,NUMP), ZFSPSUR(NFD2D,NUMP)
      REAL ZSPVOR(NFLEVL,NSPEC2),ZSPDIV(NFLEVL,NSPEC2)
      REAL ZSPT  (NFLEVL,NSPEC2),ZSPQ  (NFLEVL,NSPEC2)
      REAL ZSPSP (      NSPEC2)
      REAL ZSPUB(NFLEVL),ZSPVB(NFLEVL)

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION OF EACH SET
!                      OF OBSERVATIONS (BY WAVE NUMBER)
!           IF (LZOWA)      ==> ZONAL WAVE NUMBER
!           ELSE            ==> TOTAL WAVE NUMBER

!      --------------------------------------------------------------

!*       1. Starts COSTRA.
!           --------------
      ZFSPALT(:,:,:)=FSPALT(:,:,:)
      IF (NPSP.EQ.1) ZFSPSUR(:,:)=FSPSUR(:,:)

      IREP=0
!      --------------------------------------------------------------

!*       2. COMPUTATION OF THE COST FUNCTION AND ITS GRADIENT.
!           -------------------------------------------------

      ZSPVOR(:,:)=SPVOR(:,:)
      SPVOR(:,:)=SP5VOR(:,:)-SP7VOR(:,:)
      ZSPDIV(:,:)=SPDIV(:,:)
      SPDIV(:,:)=SP5DIV(:,:)-SP7DIV(:,:)
      ZSPT(:,:)=SPT(:,:)
      SPT(:,:)=SP5T(:,:)-SP7T(:,:)
      ZSPQ(:,:)=SPQ(:,:)
      SPQ(:,:)=SP5Q(:,:)-SP7Q(:,:)

      IF (NPSP.EQ.1) THEN
        ZSPSP(:)=SPSP(:)
        SPSP(:)=SP5SP(:)-SP7SP(:)
      ENDIF

      ZSPUB(:)=SPUB(:)
      SPUB(:)=SP5UB(:)-SP7UB(:)
      ZSPVB(:)=SPVB(:)
      SPVB(:)=SP5VB(:)-SP7VB(:)
!                  Mask Operator
      IF(LOCNORM) THEN
        CALL STEPO  ('0K0000000')
        CALL STEPOTL('0GB0L0AA0')
      ENDIF


      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPL4M(IM)-1
          KK=REAL(NSMAX)*SQRT(REAL(IM*IM)/REAL(NMSMAX*NMSMAX)
     &     + REAL((JN/4)*(JN/4))/REAL(NSMAX*NSMAX))+1.
          ISP=NESM0(IM)+JN
          IMN=NPME(IM)+JN/4

          ZSP=SIRPRG/SIRPRN/2.
          Z=ZSP*(SPSP(ISP))**2
          SPSP(ISP)=FSURSEL(1)*ZSP*SPSP(ISP)*2.
          FSPSUR(1,KK) = FSPSUR(1,KK) + Z
!                 3D Weights
          DO JLEV=1,NFLEV
            ZVOR=-RLEPINM(IMN)*SIDELP(JLEV)/2.
            ZDIV=-RLEPINM(IMN)*SIDELP(JLEV)/2.
            ZT  =RCPD*SIDELP(JLEV)/SITR/2.       
!          ZQ  =RLVTT*SIDELP(JLEV)/SIQR/2.
            ZQ=0.
!               Jr & gradJr, Vorticity
            Z=ZVOR*(SPVOR(JLEV,ISP))**2
            SPVOR(JLEV,ISP)=FALTSEL(JLEV,1)*ZVOR*SPVOR(JLEV,ISP)*2.
            FSPALT (JLEV,1,KK)=FSPALT (JLEV,1,KK)+Z
!               Jr & gradJr, Divergence
            Z=ZDIV*(SPDIV(JLEV,ISP))**2
            SPDIV(JLEV,ISP)=FALTSEL(JLEV,2)*ZDIV*SPDIV(JLEV,ISP)*2.
            FSPALT (JLEV,2,KK)=FSPALT (JLEV,2,KK)+Z
!               Jr & gradJr, Temperature
            Z=ZT*(SPT(JLEV,ISP))**2
            SPT(JLEV,ISP)=FALTSEL(JLEV,3)*ZT*SPT(JLEV,ISP)*2.
            FSPALT (JLEV,3,KK)=FSPALT (JLEV,3,KK)+Z
!               Jr & gradJr, Humidity
            Z=ZQ*(SPQ(JLEV,ISP))**2
            SPQ(JLEV,ISP)=FALTSEL(JLEV,4)*ZQ*SPQ(JLEV,ISP)*2.
            FSPALT(JLEV,4,KK)=FSPALT(JLEV,4,KK)+Z
          ENDDO
        ENDDO
      ENDDO  

      DO JLEV=1,NFLEV
        ZSPB=SIDELP(JLEV)/2.
        Z=ZSPB*(SPUB(JLEV))**2
        FUVB(1,JLEV,1)=FUVB(1,JLEV,1)+Z
        SPUB(JLEV)=ZSPB*SPUB(JLEV)*2.
        Z=ZSPB*(SPVB(JLEV))**2
        FUVB(1,JLEV,2)=FUVB(1,JLEV,2)+Z
        SPVB(JLEV)=ZSPB*SPVB(JLEV)*2.
      ENDDO

!               Adjoint Mask operator
      IF(LOCNORM)  THEN
        CALL STEPOAD('0GB0L0AA0')
      ENDIF
!               gradJ = gradJ + gradJr
      SPVOR(:,:)=SPVOR(:,:)+ZSPVOR(:,:)
      SPDIV(:,:)=SPDIV(:,:)+ZSPDIV(:,:)
      SPT(:,:)=SPT(:,:)+ZSPT(:,:)
      SPQ(:,:)=SPQ(:,:)+ZSPQ(:,:)

      SPUB(:)=SPUB(:)+ZSPUB(:)
      SPVB(:)=SPVB(:)+ZSPVB(:)

      IF (NPSP.EQ.1) THEN
        SPSP(:)=SPSP(:)+ZSPSP(:)
      ENDIF

!     ------------------------------------------------------------------

!*       3. Writes diagnostics.
!           -------------------

      IF (NDIAG.NE.0.AND..NOT.LNORT0) THEN
        ZFSPALT(:,:,:)=FSPALT(:,:,:)-ZFSPALT(:,:,:)
        ZZF=0.
        DO JMLOC=1,NUMP
          DO JVAR=1,NF3D
            DO JLEV=1,NFLEVL
              ZZF=ZZF+ZFSPALT(JLEV,JVAR,JMLOC)
            ENDDO
          ENDDO
        ENDDO
        IF (NPSP.EQ.1) THEN
          ZFSPSUR(:,:)=FSPSUR(:,:)-ZFSPSUR(:,:)
          DO JMLOC=1,NUMP
            DO JVAR=1,NFD2D
              ZZF=ZZF+ZFSPSUR(JVAR,JMLOC)
            ENDDO
          ENDDO
        ENDIF

        CALL GATHERSUM(ZZF,ZZFTOT,1)


        WRITE(UNIT=NULOUT,FMT='(1X,''SIMUL= '',I3,2X,''NSTEP = ''
     &   ,I3,2X,''CONTRIBUTION = '',E13.7)') NSIM4D, NSTEP, ZZFTOT
      ENDIF

      IF (LNORT0.AND.LWRIFI) THEN
        ZFSPALT(:,:,:)=FSPALT(:,:,:)-ZFSPALT(:,:,:)
        ILONGA=NFLEVL*NF3D*NUMP
        ILONGS=NFD2D*NUMP
        CLAR1=CFNPT0(1:5)
        WRITE(CLSPT0,'(A5,A5,I4.4)') CLAR1,'ALTIT',NSIM4D
        WRITE(UNIT=NULOUT,
     &     FMT='(1X,'' DIST. AT T0  BY  WAVE NUMBER''
     &    ,'' ON FILE '',A16)') CLSPT0
        CALL LFIECR(IREP,NFSPT0,CLSPT0,ZFSPALT,ILONGA)
        IF (NPSP.EQ.1) THEN
          ZFSPSUR(:,:)=FSPSUR(:,:)-ZFSPSUR(:,:)
          WRITE(UNIT=NULOUT,
     &      FMT='(1X,'' DIST. AT T0  BY  WAVE NUMBER''
     &     ,'' ON FILE '',A16)') CLSPT0
          WRITE(CLSPT0,'(A5,A5,I4.4)') CLAR1,'SURFA',NSIM4D
          CALL LFIECR(IREP,NFSPT0,CLSPT0,ZFSPSUR,ILONGS)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ECOSJR
