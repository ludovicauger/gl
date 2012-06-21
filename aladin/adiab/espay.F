      SUBROUTINE ESPAY(CDCONF)

!**** *ESPAY* - Update of R.H.S. for S.-I. solver in non hydrostatic
!     Purpose :  It retrieves the temporarily saved original R.H.S.
!     -------    from SPABCx tables and makes correction by Y term


!** Interface :
!   ----------
!              *CALL* *ESPAY
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            None

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 95-02-26
!        Modified : 95-06-07  F90-LD
!----------------------------------------------------------------------
      USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPSPD   ,
     &                      SPSP     ,SPEVELT1
      USE YEMSP    , ONLY : SPA1
      USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   ,SPEVELT0,
     &                      SPEVELT9
      USE YOMDYN   , ONLY : SITR     ,TDT      ,BETADT   ,SITLAF
      USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RKAPPA
      USE YOMCT0   , ONLY : LRUBC    ,LNHDYN
      USE YOMCT3   , ONLY : NSTEP
      USE YEMDYN   , ONLY : XKCOEF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
!* local arrays
      REAL ZYITER (NFLSUR,NSPEC2)
      REAL ZGPT   (       NSPEC2)
      REAL ZEVITER(       NSPEC2)
!----------------------------------------------------------------------
      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I' .OR. CDCONF.EQ.'Y') THEN
!*    1. Copy "Y" to local array
!    -----------------------------------
        IF (LNHDYN) THEN
          ZYITER (:,:) = SPSPD(:,:)
        ELSEIF (LRUBC) THEN
          ZGPT (:)     = SPSP(:)
        ENDIF
!----------------------------------------------------------------------
!*    2. Retrieve original R.H.S.
!    -----------------------------
        SPA3(:,:,:) = SPA3BC(:,:,:)
        SPA2(:,:)   = SPA2BC(:,:)
        SPA1(:,:)   = SPA1BC(:,:)
!----------------------------------------------------------------------
C     3. Comput. of (m*Eta_top_dot) spectr. coef.
C     ------------------------------------------
        IF (LRUBC) THEN
C-------------------------------------------------------
          STPUB=0.0
          SPPUB=0.0
C------------------------------------------------------
          ZBDT=0.5*TDT*BETADT
          IF (NSTEP==0) THEN
            DO JSE=1,NSPEC2
              SPEVELT1(JSE)=sign(1.,TDT)*XKCOEF((JSE-1)/4+1)*ZGPT(JSE)
              ZEVITER(JSE)=0.
            ENDDO
            SPEVELT9=SPEVELT1
            SPEVELT0=SPEVELT1
          ELSE
            SPEVELT9=SPEVELT0
            SPEVELT0=SPEVELT1
            DO JSE=1,NSPEC2
              SPEVELT1(JSE)=sign(1.,TDT)*XKCOEF((JSE-1)/4+1)*ZGPT(JSE)
              ZEVITER(JSE)=ZBDT*(SPEVELT1(JSE)-
     &                   2*SPEVELT0(JSE)+SPEVELT9(JSE))
            ENDDO
          ENDIF
C
C
C*    4. Make corrections related to RUBC
C    ----------------------
C
C STPUB, SPPUB is only provisional tuning solution,
C   should be replaced by introduction of new special
C   SITRUB, SIPRUB coeficients
          DO JLEV = 1, NFLSUR
            DO JSE  = 1, NSPEC2
             SPT(JLEV,JSE)=SPT(JLEV,JSE)+STPUB*SITR*RKAPPA*ZEVITER(JSE)/
     S                            SITLAF(JLEV)
             SPSP(JSE)=SPSP(JSE)+SPPUB*ZEVITER(JSE)
            ENDDO
          ENDDO
        ENDIF

C*    5. Make corrections.
C    ----------------------
C
        IF (LNHDYN) THEN
          SPT(:,:)   = SPT(:,:)   - RD*SITR*ZYITER(:,:)/RCVD
          SPSPD(:,:) = SPSPD(:,:) - RCPD *  ZYITER(:,:)/RCVD
        ENDIF
C
        IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'I') THEN
          DEALLOCATE(SPA3BC)
          DEALLOCATE(SPA2BC)
          DEALLOCATE(SPA1BC)
        ENDIF
      ENDIF
      RETURN
      END SUBROUTINE ESPAY
