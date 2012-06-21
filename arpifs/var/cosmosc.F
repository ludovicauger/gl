      SUBROUTINE COSMOSC

!**** *COSMOSC*  - COST FUNCTION IN SPECTRAL SPACE WITH MOSCA

!     Purpose.
!     --------
!     EVALUATE COST-FUNCTION AND GRADIENT, MONITOR SCALAR PRODUCT

!**   Interface.
!     ----------
!        *CALL* *COSMOSC

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!                  Original : 87-10-15 under the name COSTRA
!       Modified F.Bouttier : 95-04-12 transferred to routine COSMOSC
!       Modified L.Isaksen  : 95-06-06 Reordering of spectral arrays
!       Modified M.Hamrud   : 95-10-30 Removed CLCONF
!       Modified L.Isaksen  : 96-04-04 Adapted for Message Passing
!       Modified E.Holm     : 97-12-01 Ozone included
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NF3D     ,NFD2D    ,NSMAX    ,
     &            NSPEC2   ,NUMP     ,LSPO3
      USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
      USE YOMCST   , ONLY : RCPD
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPT      ,SPQ      ,SPO3     ,
     &            SP5T     ,SP5Q     ,SP5O3    ,SP7T     ,SP7Q     ,
     &            SP7O3    ,SPSP     ,SP5SP    ,SP7SP
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,LZOWA    ,LNORT0
      USE YOMLCZ   , ONLY : LOCNORM
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
      CHARACTER*16 CLSPT0,CLAR1*5
      REAL ZFSPALT(NFLEVL,NF3D,NUMP), ZFSPSUR(NFD2D,NUMP)
      REAL ZSPVOR(NFLEVL,NSPEC2),ZSPDIV(NFLEVL,NSPEC2)
      REAL ZSPT  (NFLEVL,NSPEC2),ZSPQ  (NFLEVL,NSPEC2)
      REAL ZSPO3 (NFLEVL,NSPEC2),ZSPSP (      NSPEC2)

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

! Store gradient in local array, store difference traj-ref in spa3
      ZSPVOR(:,:)=SPVOR(:,:)
      SPVOR(:,:)=SP5VOR(:,:)-SP7VOR(:,:)
      ZSPDIV(:,:)=SPDIV(:,:)
      SPDIV(:,:)=SP5DIV(:,:)-SP7DIV(:,:)
      ZSPT(:,:)=SPT(:,:)
      SPT(:,:)=SP5T(:,:)-SP7T(:,:)
      ZSPQ(:,:)=SPQ(:,:)
      SPQ(:,:)=SP5Q(:,:)-SP7Q(:,:)
      IF (LSPO3) THEN
        ZSPO3(:,:)=SPO3(:,:)
        SPO3(:,:)=SP5O3(:,:)-SP7O3(:,:)
      ENDIF


      IF (NPSP.EQ.1) THEN
        ZSPSP(:)=SPSP(:)
        SPSP(:)=SP5SP(:)-SP7SP(:)
      ENDIF

      IF(LOCNORM) THEN
        CALL STEPO  ('0K0000000')
        CALL STEPOTL('0GB0L0AA0')
      ENDIF

      ZN=0.
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMET=1.+REAL(MIN(IM,1))
        DO JIR=0,MIN(IM,1)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            IF(LZOWA)THEN
              IX=JMLOC
            ELSE
              IX=JN+1
            ENDIF
            CALL ABOR1('COSMOSC ERROR - RANDOMIZATION ROUTINE MISSING')
!            G05DDF is a Gaussian generator from NAG (F.Bouttier)
!            ZN=G05DDF(0.,1.)
            IF (NPSP.EQ.1) THEN
              ZSP=SIRPRG/SIRPRN/2.
              FSPSUR(1,IX)=FSPSUR(1,IX)+.5*ZN*ZN
              SPSP(INM)=SQRT(FSURSEL(1)*ZSP/ZMET*2.)*ZN
            ENDIF
            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
              ZVOR=-RLAPIN(JN)*SIDELP(ILEV)/2.
              ZDIV=-RLAPIN(JN)*SIDELP(ILEV)/2.
              ZT  =RCPD*SIDELP(ILEV)/SITR/2.
!             ZQ  =RLVTT*SIDELP(ILEV)/SIQR/2.
              ZQ=0.
              CALL ABOR1('COSMOSC ERROR - RANDOMIZATION ROUTINE 
     &         MISSING')
!            G05DDF is a Gaussian generator from NAG (F.Bouttier)
!            ZN=G05DDF(0.,1.)
              FSPALT(JLEV,1,IX)=FSPALT(JLEV,1,IX)+.5*ZN*ZN
              SPVOR(JLEV,INM)=SQRT(FALTSEL(ILEV,1)*ZVOR/ZMET*2.)*ZN
              CALL ABOR1('COSMOSC ERROR - RANDOMIZATION ROUTINE 
     &         MISSING')
!            G05DDF is a Gaussian generator from NAG (F.Bouttier)
!            ZN=G05DDF(0.,1.)
              FSPALT(JLEV,2,IX)=FSPALT(JLEV,2,IX)+.5*ZN*ZN
              SPDIV(JLEV,INM)=SQRT(FALTSEL(ILEV,2)*ZDIV/ZMET*2.)*ZN
              CALL ABOR1('COSMOSC ERROR - RANDOMIZATION ROUTINE 
     &         MISSING')
!            G05DDF is a Gaussian generator from NAG (F.Bouttier)
!            ZN=G05DDF(0.,1.)
              FSPALT(JLEV,3,IX)=FSPALT(JLEV,3,IX)+.5*ZN*ZN
              SPT(JLEV,INM)=SQRT(FALTSEL(ILEV,3)*ZT/ZMET*2.)*ZN
              CALL ABOR1('COSMOSC ERROR - RANDOMIZATION ROUTINE 
     &         MISSING')
!            G05DDF is a Gaussian generator from NAG (F.Bouttier)
!            ZN=G05DDF(0.,1.)
              FSPALT(JLEV,4,IX)=FSPALT(JLEV,4,IX)+.5*ZN*ZN
              SPQ(JLEV,INM)=SQRT(FALTSEL(ILEV,4)*ZQ/ZMET*2.)*ZN
            ENDDO
            IF (LSPO3) THEN
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                ZO3=0.
!              G05DDF is a Gaussian generator from NAG (F.Bouttier)
!              ZN=G05DDF(0.,1.)
                FSPALT(JLEV,5,IX)=FSPALT(JLEV,5,IX)+.5*ZN*ZN
                SPO3(JLEV,INM)=SQRT(FALTSEL(ILEV,5)*ZO3/ZMET*2.)*ZN
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDDO

      IF(LOCNORM) THEN
        CALL STEPOAD('0GB0L0AA0')
      ENDIF   

      SPVOR(:,:)=SPVOR(:,:)+ZSPVOR(:,:)
      SPDIV(:,:)=SPDIV(:,:)+ZSPDIV(:,:)
      SPT(:,:)=SPT(:,:)+ZSPT(:,:)
      SPQ(:,:)=SPQ(:,:)+ZSPQ(:,:)
      IF (LSPO3) SPO3(:,:)=SPO3(:,:)+ZSPO3(:,:)

      IF (NPSP.EQ.1) THEN
        SPSP(:)=SPSP(:)+ZSPSP(:)
      ENDIF

!     ------------------------------------------------------------------

!*       3. Writes diagnostics.
!           -------------------

      IF (NDIAG.NE.0.AND..NOT.LNORT0) THEN  ! LI : Is it OK ?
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

        IF (NPROC.GT.1) THEN
          CALL GATHERSUM(ZZF,ZZFTOT,1)
          ZZF=ZZFTOT
        ENDIF

        WRITE(UNIT=NULOUT,FMT='(1X,''SIMUL= '',I3,2X,''NSTEP = ''
     &   ,I3,2X,''CONTRIBUTION = '',E13.7)') NSIM4D, NSTEP, ZZF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COSMOSC
