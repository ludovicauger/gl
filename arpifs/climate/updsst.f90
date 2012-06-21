!----------------------------------------------------------------------
       SUBROUTINE UPDSST ( KPROMA, KSTART, KPROF, KFNUDG, KCSS,
!----------------------------------------------------------------------
! - INPUT 1D
     &           PXNUDG,
     &           PVUST,
! - IN/OUT 1D
     &           PTS,  PTP,  PWS,  PWP,  PSNS,
     &           PITM, PALB, PEMI, PZ0F, PZ0H, PD2,  PIVEG)
!****
!     ------------------------------------------------------------------
 
!     UPDATING SST AND MISCELLANEOUS IN CASE OF NUDGING
 
!     INDEED, UPDCLI DEFINES ONCE A DAY THE OPEN SEA/SEA ICE PROPERTIES
!     FROM THE CONTENT OF BCOND FILES. HERE WE USE AT EACH TIME STEP
!     THE CONTENT OF THE NUDGING FILES, WHICH MAY BE QUITE DIFFERENT
 
!     WHEN ISBA IS DESACTIVATED (LSOLV=.FALSE.), 
!     ONE SHOULD USE LMCC02=.FALSE.,
!     SO THAT ITM=0 OVER SEA ICE, SINCE THERE IS NO WAY TO
!     DISCRIMINATE SEA AND SEA ICE (EXCEPT THE OLD TEST ON
!     TPCLIM=TMERGL WE DO NOT RECOMMEND)
 
!     SORRY WILLIAM, THE OTHER COMMENTS USE MOLIERE LANGUAGE
 
!     ------------------------------------------------------------------
 
!     ARGUMENTS D ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : BORNE INITIALE HORIZONTALE DES CALCULS
!       KPROF : BORNE FINALE HORIZONTALE DES CALCULS
!       KFNUDG  : NBRE DE PAS DE TEMPS D'ANALYSE A INTERPOLER
!       KCSS    : NBRE DE NIVEAUX DANS LE SOL PROFOND
 
!     ENTREES
!     -------
!       PXNUDG(KFNUDG) : COEFFICIENTS TEMPORELS
!       PVUST(KPROMA,KFNUDG) : REFERENCE POUR TEMPE SURFACE
 
!     ARGUMENTS IMPLICITES
!     --------------------
!       INDICATEURS LOGIQUES    = COMMON /YOMPHY /: LSOLV
!       COEFF DE RAPPEL = COMMON /YOMNUD /
 
!     SORTIES
!     -------
!       PTS   : TEMPERATURE DE SURFACE
!       PTP   : TEMPERATURE PROFONDE
!       PWS   : RESERVOIR DE SURFACE
!       PWP   : RESERVOIR PROFOND   
!       PSNS  : RESERVOIR DE NEIGE  
!       PITM  : MASQUE TERRE-MER
!       PALB  : ALBEDO
!       PEMIS : EMISSIVITE
!       PZ0F  : LONGUEUR DE RUGOSITE
!       PZ0H  : LONGUEUR DE RUGOSITE THERMIQUE
!       PD2   : PROFONDEUR RACINAIRE
!       PIVEG : TYPE DE VEGETATION
 
!     IMPROVISE PAR
!     ------------- 
!       MICHEL DEQUE
 
!     AVEC LES MODIFS DE
!     ------------------ 
 
!     ------------------------------------------------------------------
 
      USE YOMPHY   , ONLY : LSOLV
      USE YOMCST   , ONLY : RG
      USE YOMPHY1  , ONLY : ALBGLA,ALBMER,EMMGLA,EMMMER,NTVGLA,NTVMER,
     &                      RD1,RD2GLA,RD2MER,RZ0GLA,RZ0MER,
     &                      RZHGLA,RZHMER,TMERGL
      USE YOMMCC   , ONLY : LMCC02
      USE YOMDPHY  , ONLY : NVCLIV
 
      IMPLICIT LOGICAL (L)
 
      REAL PXNUDG(KFNUDG)
      REAL PVUST(KPROMA,KFNUDG)
      REAL PTS(KPROMA), PWS(KPROMA), PWP(KPROMA)
      REAL PSNS(KPROMA), PTP(KPROMA,KCSS)
      REAL PITM(KPROMA), PALB(KPROMA), PEMI(KPROMA), PZ0F(KPROMA) 
      REAL PZ0H(KPROMA), PD2(KPROMA),  PIVEG(KPROMA)

      INTEGER, PARAMETER :: JPKZ = KIND(PIVEG)

      REAL ZREF(KPROMA)
 
!*
!     ------------------------------------------------------------------
!     1.- MISE A JOUR SUR MER/BANQUISE
 
100   CONTINUE
      ZWXMER=1000.*RD2MER
      ZWXGLA=1000.*RD2GLA
      ZWXSUR=1000.*RD1
!      ZREF :  TEMPERATURE DE SURFACE DE RAPPEL
      DO JROF = KSTART,KPROF
        ZREF(JROF)=0.
      ENDDO
      DO JSTEP=1,KFNUDG 
        DO JROF = KSTART,KPROF
          ZREF(JROF)=ZREF(JROF)+PVUST(JROF,JSTEP)*PXNUDG(JSTEP)
        ENDDO
      ENDDO
!      BOUCLE SUR LES POINTS DE MER OU BANQUISE      
      DO JROF = KSTART,KPROF
        IF(LSOLV) THEN
          LLMEGL=(NINT(PIVEG(JROF)).EQ.NTVMER.OR.
     &           (10*NINT(PIVEG(JROF))).EQ.(10*NTVGLA+1))
        ELSE
          LLMEGL=(PITM(JROF).LT..5)
        ENDIF
        IF(LLMEGL)THEN
          IF(ZREF(JROF).GT.TMERGL) THEN
!         Mer libre
            PITM(JROF)=0.
            PIVEG(JROF)=REAL(NTVMER,JPKZ)
            PZ0F(JROF)=RZ0MER*RG
            PALB(JROF)=ALBMER
            PEMI(JROF)=EMMMER
            PTS(JROF)=ZREF(JROF)
            DO JCSS=1,KCSS
              PTP(JROF,JCSS)=ZREF(JROF)
            ENDDO
            PWS(JROF)=ZWXSUR
            PWP(JROF)=ZWXMER
            PSNS(JROF)=0.
            IF(LSOLV)THEN
              PD2(JROF)=RD2MER
              IF(NVCLIV.GE.8)THEN
                PZ0H(JROF)=RZHMER*RG
              ENDIF
            ENDIF
          ELSE    
!         Glace de mer
            IF(LMCC02)THEN
              PITM(JROF)=1.
            ELSE
              PITM(JROF)=0.
            ENDIF
            PIVEG(JROF)=REAL(NTVGLA,JPKZ)+.1
            PZ0F(JROF)=RZ0GLA*RG
            PALB(JROF)=ALBGLA
            PEMI(JROF)=EMMGLA
            PTS(JROF)=ZREF(JROF)
            DO JCSS=1,KCSS
              PTP(JROF,JCSS)=ZREF(JROF)
            ENDDO
            PWS(JROF)=ZWXSUR
            PWP(JROF)=ZWXGLA
            IF(LSOLV)THEN
              PD2(JROF)=RD2GLA
              IF(NVCLIV.GE.8)THEN
                PZ0H(JROF)=RZHGLA*RG
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDDO
 
      RETURN
      END SUBROUTINE UPDSST
