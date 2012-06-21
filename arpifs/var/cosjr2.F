      SUBROUTINE COSJR2

!**** *COSJR2*  - COST FUNCTION IN SPECTRAL SPACE, 2D

!     Purpose.
!     --------
!     EVALUATE THE 2D COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSJR2D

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
!       Modified F.Bouttier : 95-04-12 transferred to routine COSJR2
!       Modified L.Isaksen  : 95-06-06 Reordering of spectral arrays
!       Modified P.Courtier : 96-02-04 config. 122 and 123
!       Modified L.Isaksen  : 96-04-04 Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NF3D     ,NFD2D    ,NSMAX    ,
     &            NSPEC2   ,NUMP
      USE YOMDYN   , ONLY : REFGEO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPSP     ,SP5SP    ,SP7SP
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
      USE YOMVAR   , ONLY : LZOWA    ,LMOSCA
      USE YOMCVA   , ONLY : NVA3D    ,NVA2D
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
      CHARACTER*16 CLSPT0,CLAR1*5
      REAL ZFSPALT(NFLEVL,NF3D,NUMP), ZFSPSUR(NFD2D,NUMP)
      REAL ZSPVOR(NFLEVL,NSPEC2),ZSPDIV(NFLEVL,NSPEC2)
      REAL ZSPT  (NFLEVL,NSPEC2),ZSPQ  (NFLEVL,NSPEC2)
      REAL ZSPSP (      NSPEC2)

!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION FROM COSJR

!           IF (LZOWA)      ==> ZONAL WAVE NUMBER
!           ELSE            ==> TOTAL WAVE NUMBER

!      --------------------------------------------------------------

!*       1. Starts COSTRA.
!           --------------

      IF(LMOSCA)THEN
        WRITE(NULOUT,'('' COSTRA 2D ==== MOSCA '')')
      ELSE
        WRITE(NULOUT,'('' COSTRA 2D ====       '')')
        ZFSPALT(:,:,:)=FSPALT(:,:,:)
        IF (NPSP.EQ.1) ZFSPSUR(:,:)=FSPSUR(:,:)
      ENDIF

      IREP=0

!*    2. COMPUTATIONS FOR Jref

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
            IF(LMOSCA)THEN
              WRITE(UNIT=NULOUT,FMT='('' LMOSCA =.F. FOR 12x! '')')
              CALL ABOR1('COSTRA')
            ELSE
              IF(NVA2D(1).EQ.1.AND.NPSP.EQ.1)THEN
                ZSP=1./2.
                Z=ZMET*ZSP*(SP5SP(INM)-SP7SP(INM))**2
                SPSP(INM)=SPSP(INM)+FSURSEL(1)*ZSP*
     &            (SP5SP(INM)-SP7SP(INM))*2.
                FSPSUR(1,IX) = FSPSUR(1,IX) + Z
              ENDIF 
            ENDIF
            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
              ZRGEO=REFGEO
              ZVOR=-RLAPIN(JN)*ZRGEO/2.
              ZDIV=-RLAPIN(JN)*ZRGEO/2.
              IF(LMOSCA)THEN
                WRITE(UNIT=NULOUT,FMT='('' LMOSCA =.F. FOR 12x! '')')
                CALL ABOR1('COSTRA')
              ELSE
                Z=ZMET*ZVOR*(SP5VOR(JLEV,INM)-SP7VOR(JLEV,INM))**2
                IF(NVA3D(1,JLEV).EQ.1)THEN  
                  SPVOR(JLEV,INM)=SPVOR(JLEV,INM)+FALTSEL(ILEV,1)*ZVOR
     &                       *(SP5VOR(JLEV,INM)-SP7VOR(JLEV,INM))*2.
                  FSPALT (JLEV,1,IX)=FSPALT (JLEV,1,IX)+Z
                ENDIF
                IF(NVA3D(2,JLEV).EQ.1)THEN  
                  Z=ZMET*ZDIV*(SP5DIV(JLEV,INM)-SP7DIV(JLEV,INM))**2
                  SPDIV(JLEV,INM)=SPDIV(JLEV,INM)+FALTSEL(ILEV,2)*ZDIV
     &                *(SP5DIV(JLEV,INM)-SP7DIV(JLEV,INM))*2.
                  FSPALT (JLEV,2,IX)=FSPALT (JLEV,2,IX)+Z
                ENDIF  
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!*       5. Writes diagnostics.
!           -------------------

      IF(.NOT.LMOSCA)THEN
        ZFSPALT(:,:,:)=FSPALT(:,:,:)-ZFSPALT(:,:,:)
        ZZF=0.
        DO JMLOC=1,NUMP
          DO JVAR=1,NF3D
            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
              ZZF=ZZF+ZFSPALT(JLEV,JVAR,JMLOC)*FALTSEL(ILEV,JVAR)
            ENDDO
          ENDDO
        ENDDO
        IF (NPSP.EQ.1) THEN
          DO JMLOC=1,NUMP
            DO JVAR=1,NFD2D
              ZZF=ZZF+ZFSPSUR(JVAR,JMLOC)*FSURSEL(JVAR)
            ENDDO
          ENDDO
        ENDIF

        IF (NPROC.GT.1) THEN
          CALL GATHERSUM(ZZF,ZZFTOT,1)
          ZZF=ZZFTOT
        ENDIF


        WRITE(UNIT=NULOUT,FMT='(1X,''COSJR2: COST FUNCTION = '',E13.7)')
     &      ZZF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COSJR2
