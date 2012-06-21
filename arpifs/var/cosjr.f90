      SUBROUTINE COSJR

!**** *COSJR*  - COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSJR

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------

!                  Original : 87-10-15 under the name COSTRA
!       Modified F.Bouttier : 95-04-12 transferred to routine COSJR
!       Modified L.Isaksen  : 95-06-06 Reordering of spectral arrays
!       Modified M.Hamrud   : 95-10-30 removed CLCONF
!       Modified L.Isaksen  : 96-04-04 Adapted for Message Passing
!       Modified E.Holm     : 97-12-01 Ozone included
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NF3D     ,NFD2D    ,NSMAX    ,
     &            NSPEC2   ,NUMP     ,LSPO3
      USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
      USE YOMLUN   , ONLY : NULOUT   ,NFSPT0
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
      USE YOMCST   , ONLY : RCPD
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPT      ,SPQ      ,SPO3     ,
     &            SP5T     ,SP5Q     ,SP5O3    ,SP7T     ,SP7Q     ,
     &            SP7O3    ,SPSP     ,SP5SP    ,SP7SP
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,LZOWA    ,LNORT0   ,
     &            LWRIFI
      USE YOMOP    , ONLY : CFNPT0
      USE YOMLCZ   , ONLY : LOCNORM
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
      CHARACTER*16 CLSPT0,CLAR1*5
      REAL ZFSPALT(NFLEVL,NF3D,NUMP), ZFSPSUR(NFD2D,NUMP)
      REAL ZSPVOR(NFLEVL,NSPEC2),ZSPDIV(NFLEVL,NSPEC2)
      REAL ZSPT  (NFLEVL,NSPEC2),ZSPQ  (NFLEVL,NSPEC2)
      REAL ZSPO3 (NFLEVL,NSPEC2),ZSPSP (       NSPEC2)

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION FROM COSJR 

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

!                  compute Xfcast - Xref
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
!                  Mask Operator
      IF(LOCNORM) THEN
        CALL STEPO  ('0K0000000')
        CALL STEPOTL('0GB0L0AA0')
      ENDIF

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMET=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(IM,1)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            IF(LZOWA)THEN
              IX=JMLOC
            ELSE
              IX=JN+1
            ENDIF
!              Jr & gradJr, Surface Pressure
            IF (NPSP.EQ.1) THEN
              ZSP=SIRPRG/SIRPRN/2.
              Z=ZMET*ZSP*(SPSP(INM))**2
              SPSP(INM)=FSURSEL(1)*ZSP*SPSP(INM)*2.
              FSPSUR(1,IX) = FSPSUR(1,IX) + Z
            ENDIF
!              3D Weights
            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
!            The gradient gets good if I put SIDELP=1. Why?(F. Bouttier)
              ZVOR=-RLAPIN(JN)*SIDELP(ILEV)/2.
              ZDIV=-RLAPIN(JN)*SIDELP(ILEV)/2.
              ZT  =RCPD*SIDELP(ILEV)/SITR/2.
!             ZQ  =RLVTT*SIDELP(ILEV)/SIQR/2.
              ZQ=0.
!               Jr & gradJr, Vorticity
              Z=ZMET*ZVOR*(SPVOR(JLEV,INM))**2
              SPVOR(JLEV,INM)=FALTSEL(ILEV,1)*ZVOR*SPVOR(JLEV,INM)*2.
              FSPALT (JLEV,1,IX)=FSPALT (JLEV,1,IX)+Z
!               Jr & gradJr, Divergence
              Z=ZMET*ZDIV*(SPDIV(JLEV,INM))**2
              SPDIV(JLEV,INM)=FALTSEL(ILEV,2)*ZDIV*SPDIV(JLEV,INM)*2.
              FSPALT (JLEV,2,IX)=FSPALT (JLEV,2,IX)+Z
!               Jr & gradJr, Temperature
              Z=ZT*ZMET*(SPT(JLEV,INM))**2
              SPT(JLEV,INM)=FALTSEL(ILEV,3)*ZT*SPT(JLEV,INM)*2.
              FSPALT (JLEV,3,IX)=FSPALT (JLEV,3,IX)+Z
!               Jr & gradJr, Humidity
              Z=ZMET*ZQ*(SPQ(JLEV,INM))**2
              SPQ(JLEV,INM)=FALTSEL(ILEV,4)*ZQ*SPQ(JLEV,INM)*2.
              FSPALT (JLEV,4,IX)=FSPALT (JLEV,4,IX)+Z
            ENDDO
            IF (LSPO3) THEN
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                ZO3=0.
!                 Jr & gradJr, Ozone
                Z=ZMET*ZO3*(SPO3(JLEV,INM))**2
                SPO3(JLEV,INM)=FALTSEL(ILEV,5)*ZO3*SPO3(JLEV,INM)*2.
                FSPALT (JLEV,5,IX)=FSPALT (JLEV,5,IX)+Z
              ENDDO
            ENDIF
          ENDDO
        ENDDO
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
      IF (LSPO3) SPO3(:,:)=SPO3(:,:)+ZSPO3(:,:)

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
      END SUBROUTINE COSJR
