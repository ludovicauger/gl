      SUBROUTINE COSGG

!**** *COSGG*  - COST FUNCTION IN GRID POINT

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSGG*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        ? ? ?

!     Externals.
!     ----------
!        REESPESM : Transform from grid point to spectral space

!     Reference.
!     ----------
!        ! ! !

!     Author.
!     -------
!        Laurent LABBE *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 93-06-02
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZGPGR layout
!        Modified : 96-04-04 L.Isaksen   Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVL   ,NF3D     ,
     &            NFD2D    ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPSP     ,SP5SP
      USE YOMLEG   , ONLY : RW
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMSENS  , ONLY : RPLON    ,RPLAT
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
      CHARACTER*16 CLSPT0,CLAR1*5
      REAL ZFSPALT(NFLEVL,NF3D,NUMP), ZFSPSUR(NFD2D,NUMP)
      REAL ZSPGR(1,NSPEC2)
      REAL ZGPGR(NBDYSZ)

!     ZFSPALT(.,.,.) : CONTRIBUTION TO THE COST FUNCTION FROM COSGG 
!     ZFSPSUR(.,.)     FOR ALT AND SUR

!      --------------------------------------------------------------

!*       1. Starts COSGG.
!           -------------

      WRITE(NULOUT,'('' COSTRA ====       '')')

      ZFSPALT(:,:,:)=FSPALT(:,:,:)
      IF (NPSP.EQ.1) ZFSPSUR(:,:)=FSPSUR(:,:)

!      --------------------------------------------------------------

!*       2. Finds the nearest grid point
!           ----------------------------

      ZDLON=360./NDLON
      IF(RPLON.LE.0) RPLON=RPLON+360.
      IPLON=1+NINT(RPLON/ZDLON)
      IF(IPLON.GE.NDLON) IPLON=1

      ZDLAT=-180.*4./(4.*REAL(NDGL)+2.)
      ZILAT=90.-180.*3./(4.*REAL(NDGL)+2.)
      IPLAT=1+NINT((RPLAT-ZILAT)/ZDLAT)

      ZPLON=ZDLON*(IPLON-1)
      ZPLAT=ZILAT+ZDLAT*(IPLAT-1)
!     ----------------------------------------------------------------

!*      3. Computation of the gradient: DJ = R
!          -----------------------------------

      ZGPGR(:) = 0.
      ZGPGR(IPLON+NSTAGP(IPLAT))=NDLON/RW(IPLAT)

      CALL REESPESM(1,1,ZSPGR,ZGPGR)
!     ----------------------------------------------------------------

!*    4. Computation of J = < R , X > on the sphere

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMET=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            IF (NPSP.EQ.1) THEN
              Z=ZMET*ZSPGR(1,INM)*SP5SP(INM)
              SPSP(INM)=SPSP(INM)+FSURSEL(1)*ZSPGR(1,INM)
              FSPSUR(1,JMLOC) = FSPSUR(1,JMLOC) + Z
            ENDIF
            DO JLEV=1,NFLEVL
              Z=0.
              SPVOR(JLEV,INM)=SPVOR(JLEV,INM)
              FSPALT(JLEV,1,JMLOC)=FSPALT(JLEV,1,JMLOC)+Z
              Z=0.
              SPDIV(JLEV,INM)=SPDIV(JLEV,INM)
              FSPALT(JLEV,2,JMLOC)=FSPALT(JLEV,2,JMLOC)+Z
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!*       5. Writes diagnostics.
!           -------------------

      ZZF=0.
      DO JMLOC=1,NUMP
        DO JVAR=1,NF3D
          DO JLEV=1,NFLEVL
            ZZF=ZZF+(FSPALT(JLEV,JVAR,JMLOC)-ZFSPALT(JLEV,JVAR,JMLOC))*
     &               FALTSEL(MYLEVS(JLEV),JVAR)
          ENDDO
        ENDDO
      ENDDO
      IF (NPSP.EQ.1) THEN
        DO JMLOC=1,NUMP
          DO JVAR=1,NFD2D
            ZZF=ZZF+
     &         (FSPSUR(JVAR,JMLOC)-ZFSPSUR(JVAR,JMLOC))*FSURSEL(JVAR)
          ENDDO
        ENDDO
      ENDIF
      IF (NPROC.GT.1) THEN
        CALL GATHERSUM(ZZF,ZZFTOT,1) 
        ZZF=ZZFTOT
      ENDIF

      WRITE(NULOUT,FMT='('' ** COSGG ** '')')
      WRITE(NULOUT,FMT='('' => Chosen point Lon:'',E13.7)') RPLON
      WRITE(NULOUT,FMT='(''                 Lat:'',E13.7)') RPLAT
      WRITE(NULOUT,FMT='('' => Nearest grid-point Lon:'',E13.7)')
     &                         ZPLON
      WRITE(NULOUT,FMT='('' =>                    Lat:'',E13.7)')
     &                         ZPLAT
      WRITE(UNIT=NULOUT,FMT='(1X,'' COST FUNCTION = '',E13.7)') ZZF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COSGG
