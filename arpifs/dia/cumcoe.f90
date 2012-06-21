      SUBROUTINE CUMCOE(KPROMA,KSTA,KEND,KSTGLO,KGL1,KGL2,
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

!       KPROMA         - HORIZONTAL DIMENSION                 (INPUT)
!       KSTA,KEND      - START AND END INDEX OF NPROMA CHUNK  (INPUT)
!       KSTGLO         - START ADDRESS OF CHUNK               (INPUT)
!       KGL1,KGL2      - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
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
!   22.02.96  T Stockdale:  Introduce NSTABUF to allow S-Lagrangian
!   18.09.96  T.Stockdale:  Corrected version of Cy15r2 changes
!   08.09.98  T.Stockdale:  Working version for LMESSP=true
!     ------------------------------------------------------------------


      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NSTAGP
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


! ********
      IF(LMESSP) THEN
! ********

      IBEG=KSTGLO-1
      DO JROF=KSTA,KEND
         IL=IBEG+JROF
         STRSU(IL)  =STRSU(IL)  + PSTRTU(JROF)*TSTEP
         STRSV(IL)  =STRSV(IL)  + PSTRTV(JROF)*TSTEP
         RUIST(IL)  =RUIST(IL)  +(PRUISS(JROF)+PRUISP(JROF))*TSTEP
         FHUML(IL)  =FHUML(IL)  +(PFPLCL(JROF)+PFPLSL(JROF))*TSTEP
         FHUMN(IL)  =FHUMN(IL)  +(PFPLCN(JROF)+PFPLSN(JROF))*TSTEP
         FRSOS(IL,1)=FRSOS(IL,1)+ PFRSO(JROF,1)*TSTEP
         FCHLL(IL,1)=FCHLL(IL,1)+ PFCLL(JROF,1)*TSTEP
         FCHLN(IL,1)=FCHLN(IL,1)+ PFCLN(JROF,1)*TSTEP
         FCHSS(IL,1)=FCHSS(IL,1)+ PFCS (JROF,1)*TSTEP
         FCHAS(IL,1)=FCHAS(IL,1)
     &       +(PFRTH(JROF,1)+PFCLL(JROF,1)+PFCLN(JROF,1)
     &       +PFCS(JROF,1))*TSTEP
         FHUMS(IL,1)=FHUMS(IL,1)
     &       +(PFPLCL(JROF)+PFPLCN(JROF)+PFPLSL(JROF)+PFPLSN(JROF)
     &       + PDIFTQ(JROF))*TSTEP
      ENDDO

! ********
      ELSE
! ********

!     IF( LMESSP )THEN
!       IOFF=0
!     ELSE
        IOFF=1
!     ENDIF

!     write(nulout,*) 'ioff,kgl1,kgl2: ',ioff,kgl1,kgl2

      DO JGL=KGL1,KGL2
        IF( NSTAGP(JGL).EQ.0 ) GOTO 1001
        IBEG=NSTAGP(JGL)+IOFF
        IEND=NSTAGP(JGL)+IOFF+NONL(NPTRFLOFF+JGL,MYSETB)-1
!       write(nulout,*) 'ibeg,iend: ',ibeg,iend
!       write(nulout,*) 'irof(1)  : ',IOFF+NSTABUF(JGL)
!       write(nulout,*) 'irof(end): ',iend-ibeg+IOFF+NSTABUF(JGL)
!       call flush(nulout)
        DO JL=IBEG,IEND
          IROF=JL-IBEG+IOFF+NSTABUF(JGL)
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
          IBEG=NSTAGP(JGL)+IOFF
          IEND=NSTAGP(JGL)+IOFF+NONL(NPTRFLOFF+JGL,MYSETB)-1
          DO JL=IBEG,IEND
            IROF=JL-IBEG+IOFF+NSTABUF(JGL)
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

! ********
      ENDIF
! ********

      RETURN
      END SUBROUTINE CUMCOE
