      SUBROUTINE CUMCOE(KPROMA,KGL1,KGL2,
     &    PSTRDU,PSTRTU,PSTRDV,PSTRTV,
     &    PFRTH ,PFRSO ,PFCLL ,PFCLN ,PFCS,
     &    PDIFTQ,
     &    PFPLCL,PFPLCN,PFPLSL,PFPLSN,
     &    PRUISS,PRUISP)

!**** *CUMCOE* - CUMUL OF EC COUPLED FIELDS.

!     Purpose.
!     --------
!           DIAGNOSTICS OF PHYSICAL SURFACE FLUXES.

!**   Interface.
!     ----------
!        *CALL* *CUMCOE*

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       PSTRDU(KPROMA) - FLUX "GRAVITY WAVE DRAG" "U".        (INPUT)
!       PSTRTU(KPROMA) - FLUX TURBULENT DE QTE DE MVT "U".    (INPUT)
!       PSTRDV(KPROMA) - FLUX "GRAVITY WAVE DRAG" "V".        (INPUT)
!       PSTRTV(KPROMA) - FLUX TURBULENT DE QTE DE MVT "V".    (INPUT)
!       PFRTH (KPROMA,1) - FLUX DE RAYONNEMENT THERMIQUE.     (INPUT)
!       PFRSO (KPROMA,1) - FLUX DE RAYONNEMENT SOLAIRE.       (INPUT)
!       PFCLL (KPROMA,1) - FLUX DE CHALEUR LATENTE EAU.       (INPUT)
!       PFCLN (KPROMA,1) - FLUX DE CHALEUR LATENTE NEIGE      (INPUT)
!       PFCS  (KPROMA,1) - FLUX DE CHALEUR SENSIBLE           (INPUT)
!       PDIFTQ(KPROMA) - MOISTURE FLUX AT SURFACE             (INPUT)
!       PFPLCL(KPROMA) - PRECIP. CONVECTIVES LIQUIDES.        (INPUT)
!       PFPLCN(KPROMA) - PRECIP. CONVECTIVES NEIGEUSES.       (INPUT)
!       PFPLSL(KPROMA) - PRECIP. STRATIFORMES LIQUIDES.       (INPUT)
!       PFPLSN(KPROMA) - PRECIP. STRATIFORMES NEIGEUSES.      (INPUT)
!       PRUISS(KPROMA) - RUISSELLEMENT SURFACE                (INPUT)
!       PRUISP(KPROMA) - RUISSELLEMENT PROFONDEUR             (INPUT)


!        --------------------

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
!        T. Stockdale.    Based on CUMCO.

!     Modifications.
!     --------------
!   Modified 22.02.96  T Stockdale:  Introduce NSTABUF to allow S-Lagrangian
!     ------------------------------------------------------------------


      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,
     &            FHUML    ,FHUMN
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : MYSETB   ,NONL     ,NPTRFLOFF

      IMPLICIT LOGICAL (L)


      REAL PSTRDU(KPROMA)
      REAL PSTRTU(KPROMA)
      REAL PSTRDV(KPROMA)
      REAL PSTRTV(KPROMA)
      REAL PFRTH (KPROMA,1)
      REAL PFRSO (KPROMA,1)
      REAL PFCLL (KPROMA,1)
      REAL PFCLN (KPROMA,1)
      REAL PFCS  (KPROMA,1)
      REAL PDIFTQ(KPROMA)
      REAL PFPLCL(KPROMA)
      REAL PFPLCN(KPROMA)
      REAL PFPLSL(KPROMA)
      REAL PFPLSN(KPROMA)
      REAL PRUISS(KPROMA)
      REAL PRUISP(KPROMA)

!     CUMUL


      DO JGL=KGL1,KGL2
        IF( NSTAGP(JGL).EQ.0 ) GOTO 1001
        IF( LMESSP )THEN
          IBEG=NSTAGP(JGL)
          IEND=NSTAGP(JGL)+NONL(NPTRFLOFF+JGL,MYSETB)-1
        ELSE
          IBEG=NSTABUF(JGL)+1
          IEND=NSTABUF(JGL)+NLOEN(JGL)
        ENDIF
        DO JL=IBEG,IEND
          IROF=IBEG-JL+1
          STRSU(JL)=STRSU(JL)+PSTRTU(IROF)*TSTEP
          STRSV(JL)=STRSV(JL)+PSTRTV(IROF)*TSTEP
          RUIST(JL)=RUIST(JL)+(PRUISS(IROF)+PRUISP(IROF))*TSTEP
          FHUML(JL)=FHUML(JL)+(PFPLCL(IROF)+PFPLSL(IROF))*TSTEP
          FHUMN(JL)=FHUMN(JL)+(PFPLCN(IROF)+PFPLSN(IROF))*TSTEP
        ENDDO
 1001   CONTINUE
      ENDDO

!  Set JTS=1 since sub-grid scale quantities are not defined
!  in EC physics.
!  Evaporation in PDIFTQ is m/s, compatible with precipitation.

      DO JTS=1,1
        DO JGL=KGL1,KGL2
          IF( NSTAGP(JGL).EQ.0 ) GOTO 2001
          IF( LMESSP )THEN
            IBEG=NSTAGP(JGL)
            IEND=NSTAGP(JGL)+NONL(NPTRFLOFF+JGL,MYSETB)-1
          ELSE
            IBEG=NSTABUF(JGL)+1
            IEND=NSTABUF(JGL)+NLOEN(JGL)
          ENDIF
          DO JL=IBEG,IEND
            IROF=IBEG-JL+1
            FCHAS(JL,JTS)=FCHAS(JL,JTS)
     &          +(PFRTH(IROF,JTS)+PFCLL(IROF,JTS)+PFCLN(IROF,JTS)
     &          +PFCS(IROF,JTS))*TSTEP
            FRSOS(JL,JTS)=FRSOS(JL,JTS)
     &          +PFRSO(IROF,JTS)*TSTEP
            FHUMS(JL,JTS)=FHUMS(JL,JTS)
     &          +(PFPLCL(IROF)+PFPLCN(IROF)+PFPLSL(IROF)+PFPLSN(IROF)
     &          + PDIFTQ(IROF))*TSTEP
            FCHLL(JL,JTS)=FCHLL(JL,JTS)+PFCLL(IROF,JTS)*TSTEP
            FCHLN(JL,JTS)=FCHLN(JL,JTS)+PFCLN(IROF,JTS)*TSTEP
            FCHSS(JL,JTS)=FCHSS(JL,JTS)+PFCS (IROF,JTS)*TSTEP
          ENDDO
 2001     CONTINUE
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CUMCOE
