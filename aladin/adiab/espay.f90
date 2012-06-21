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
      USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,nump
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPT      ,SPSPD   ,
     &                      SPSP     ,SPEVELT1
      USE YEMSP    , ONLY : SPA1
      USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   ,SPEVELT0,
     &                      SPEVELT9
      USE YOMDYN   , ONLY : SITR     ,TDT      ,BETADT   ,SITLAF  ,
     &                      SIRPRN   ,SITRUB   ,SIPRUB
      USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD     ,RKAPPA
      USE YOMCT0   , ONLY : LRUBC    ,LNHDYN
      USE YOMCT3   , ONLY : NSTEP
      USE YEMDYN   , ONLY : XKCOEF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPLM    ,NPME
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
!     3. Comput. of (m*Eta_top_dot) spectr. coef.
!     ------------------------------------------
        IF (LRUBC) THEN
          ZBDT=0.5*TDT*BETADT
          JA=1 
          IF (NSTEP==0) THEN
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              DO JN=0,NCPLM(IM)-1
                IN=NPME(IM)+JN
                DO JB=0,3
                  SPEVELT1(JA+JB)=SIGN(1.,TDT)*ZGPT(JA+JB)*XKCOEF(IN)
                  ZEVITER (ja+jb)=0.
                ENDDO
                JA=JA+4
              ENDDO
            ENDDO  
            SPEVELT9=SPEVELT1
            SPEVELT0=SPEVELT1 
          ELSE
            SPEVELT9=SPEVELT0
            SPEVELT0=SPEVELT1
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              DO JN=0,NCPLM(IM)-1
                IN=NPME(IM)+JN
                DO JB=0,3
                  SPEVELT1(JA+JB)=SIGN(1.,TDT)*ZGPT(JA+JB)*XKCOEF(IN)
                  ZEVITER (JA+JB)=ZBDT*(SPEVELT1(JA+JB)-
     &                   2*SPEVELT0(JA+JB)+SPEVELT9(JA+JB)) 
                ENDDO
                JA=JA+4
              ENDDO
            ENDDO
          ENDIF   
!
!*    4. Make corrections related to RUBC
!    ----------------------
!
          DO JLEV = 1, NFLSUR
            DO JSE  = 1, NSPEC2
             SPT(JLEV,JSE)=SPT(JLEV,JSE)+SITRUB*RKAPPA*ZEVITER(JSE)/
     S                            SITLAF(JLEV)
             SPSP(JSE)=SPSP(JSE)+SIPRUB*ZEVITER(JSE)*SIRPRN
            ENDDO
          ENDDO
        ENDIF

!*    5. Make corrections for NH case.
!    ----------------------
!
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
