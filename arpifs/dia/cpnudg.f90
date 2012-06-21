!----------------------------------------------------------------------
      SUBROUTINE CPNUDG ( KPROMA, KSTART, KPROF, KFNUDG,
!----------------------------------------------------------------------
! - INPUT 1D
     & PPNUDG,
     & PVUST,PVUSM,PVURM,PVUSD,
! - IN/OUT 1D
     & PTS1,  PWS1,
     & PWP1,  PSNS1)
!****
!     ------------------------------------------------------------------

!     NUDGING OF SURFACE VARIABLES
!     ------------------------------------------------------------------

!     ARGUMENTS D ENTREE
!     ------------------
!       KPROMA : DIMENSION HORIZONTALE
!       KSTART : BORNE INITIALE HORIZONTALE DES CALCULS
!       KPROF : BORNE FINALE HORIZONTALE DES CALCULS
!       KFNUDG  : NBRE DE PAS DE TEMPS D'ANALYSE A INTERPOLER

! --- INPUT 1D
!     --------
!       PPNUDG(KFNUDG) : COEFFICIENTS TEMPORELS
!       PVUST(KPROMA,KFNUDG) : REFERENCE POUR TEMPE SURFACE
!       PVUSM(KPROMA,KFNUDG) : REFERENCE POUR RESER SURFACE
!       PVURM(KPROMA,KFNUDG) : REFERENCE POUR RESER PROFOND
!       PVUSD(KPROMA,KFNUDG) : REFERENCE POUR RESER NEIGE

!     ARGUMENTS IMPLICITES
!     --------------------
!       INDICATEURS LOGIQUES    = COMMON /YOMPHY /: LSOLV,LNEIGE,LSNV
!       COEFF DE RAPPEL = COMMON /YOMNUD /

!     SORTIES
!     -------
!       PTS1,  PWS1, PWP1, PSNS1, :
!       CHAMPS DE SURFACE A FAIRE EVOLUER

!     IMPROVISE PAR
!     ------------- 
!       MICHEL DEQUE

!     AVEC LES MODIFS DE
!     ------------------ 

!     ------------------------------------------------------------------


      USE YOMNUD   , ONLY : LNUDRM   ,LNUDSD   ,LNUDSM   ,LNUDST   ,
     &            XNUDRM   ,XNUDSD   ,XNUDSM   ,XNUDST

      IMPLICIT LOGICAL (L)


      REAL PPNUDG(KFNUDG)
      REAL PVUST(KPROMA,KFNUDG),PVUSM(KPROMA,KFNUDG)
      REAL PVURM(KPROMA,KFNUDG),PVUSD(KPROMA,KFNUDG)
      REAL PTS1(KPROMA), PWS1(KPROMA), PWP1(KPROMA)
      REAL PSNS1(KPROMA)
      REAL ZREF(KPROMA)

!*
!     ------------------------------------------------------------------
!     1.- CALCUL DES EVOLUTIONS

!       TEMPERATURE DE SURFACE
      IF(LNUDST) THEN
        ZUSNUD=1./(1.+XNUDST)
        DO JROF = KSTART,KPROF
          ZREF(JROF)=0.
        ENDDO
        DO JSTEP=1,KFNUDG 
          DO JROF = KSTART,KPROF
            ZREF(JROF)=ZREF(JROF)+PVUST(JROF,JSTEP)*PPNUDG(JSTEP)
          ENDDO
        ENDDO
        DO JROF = KSTART,KPROF
          PTS1(JROF)=(PTS1(JROF)+XNUDST*ZREF(JROF))*ZUSNUD
        ENDDO
      ENDIF    
!       RESERVOIR DE SURFACE
      IF(LNUDSM) THEN
        ZUSNUD=1./(1.+XNUDSM)
        DO JROF = KSTART,KPROF
          ZREF(JROF)=0.
        ENDDO
        DO JSTEP=1,KFNUDG 
          DO JROF = KSTART,KPROF
            ZREF(JROF)=ZREF(JROF)+PVUSM(JROF,JSTEP)*PPNUDG(JSTEP)
          ENDDO
        ENDDO
        DO JROF = KSTART,KPROF
          PWS1(JROF)=(PWS1(JROF)+XNUDSM*ZREF(JROF))*ZUSNUD
        ENDDO
      ENDIF    
!       RESERVOIR PROFOND
      IF(LNUDRM) THEN
        ZUSNUD=1./(1.+XNUDRM)
        DO JROF = KSTART,KPROF
          ZREF(JROF)=0.
        ENDDO
        DO JSTEP=1,KFNUDG 
          DO JROF = KSTART,KPROF
            ZREF(JROF)=ZREF(JROF)+PVURM(JROF,JSTEP)*PPNUDG(JSTEP)
          ENDDO
        ENDDO
        DO JROF = KSTART,KPROF
          PWP1(JROF)=(PWP1(JROF)+XNUDRM*ZREF(JROF))*ZUSNUD
        ENDDO
      ENDIF    
!       RESERVOIR DE NEIGE    
      IF(LNUDSD) THEN
        ZUSNUD=1./(1.+XNUDSD)
        DO JROF = KSTART,KPROF
          ZREF(JROF)=0.
        ENDDO
        DO JSTEP=1,KFNUDG 
          DO JROF = KSTART,KPROF
            ZREF(JROF)=ZREF(JROF)+PVUSD(JROF,JSTEP)*PPNUDG(JSTEP)
          ENDDO
        ENDDO
        DO JROF = KSTART,KPROF
          PSNS1(JROF)=(PSNS1(JROF)+XNUDSD*ZREF(JROF))*ZUSNUD
        ENDDO
      ENDIF    

      RETURN
      END SUBROUTINE CPNUDG
