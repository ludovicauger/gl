      SUBROUTINE CUMCODM(KLEVCO,KSTA,KEND,KSTGLO,KTS,
     &                   PSTRDU,PSTRTU,PSTRDV,PSTRTV,
     &                   PFRTH ,PFRSO ,
     &                   PFCLL ,PFCLN ,PFCS,
     &                   PFEVL ,PFEVN ,
     &                   PFPLCL,PFPLCN,PFPLSL,PFPLSN,
     &                   PRUISS,PRUISP,PFRTHDS,PWPRO,PTCLS,PSNOWH,PTSUR)

!**** *CUMCODM* - CUMUL OF COUPLED FIELDS.

!     Purpose.
!     --------
!           DIAGNOSTICS OF PHYSICAL SURFACE FLUXES.

!**   Interface.
!     ----------
!        *CALL* *CUMCODM*

!        Explicit arguments :
!        --------------------

!       KTS                    - NUMBER OF SURFACE TEMPERATURES (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS:

!       PSTRDU(NPROMM)              - FLUX "GRAVITY WAVE DRAG" "U"     (INPUT)
!       PSTRTU(NPROMM)              - FLUX TURBULENT DE QTE DE MVT "U" (INPUT)
!       PSTRDV(NPROMM)              - FLUX "GRAVITY WAVE DRAG" "V"     (INPUT)
!       PSTRTV(NPROMM)              - FLUX TURBULENT DE QTE DE MVT "V" (INPUT)
!       PFRTH (NPROMM,0:KLEVCO,KTS+1) - FLUX DE RAYONNEMENT THERMIQUE    (INPUT)
!       PFRSO (NPROMM,0:KLEVCO,KTS+1) - FLUX DE RAYONNEMENT SOLAIRE.     (INPUT)
!       PFCLL (NPROMM,KTS+1) - FLUX DE CHALEUR LATENTE EAU.     (INPUT)
!       PFCLN (NPROMM,KTS+1) - FLUX DE CHALEUR LATENTE NEIGE    (INPUT)
!       PFCS  (NPROMM,KTS+1) - FLUX DE CHALEUR SENSIBLE         (INPUT)
!       PFEVL (NPROMM,KTS+1) - FLUX D'EVAPORATION EAU           (INPUT)
!       PFEVN (NPROMM,KTS+1) - FLUX D'EVAPORATION NEIGE         (INPUT)
!       PFPLCL(NPROMM)              - PRECIP. CONVECTIVES LIQUIDES.    (INPUT)
!       PFPLCN(NPROMM)              - PRECIP. CONVECTIVES NEIGEUSES.   (INPUT)
!       PFPLSL(NPROMM)              - PRECIP. STRATIFORMES LIQUIDES.   (INPUT)
!       PFPLSN(NPROMM)              - PRECIP. STRATIFORMES NEIGEUSES.  (INPUT)
!       PRUISS(NPROMM)              - RUISSELLEMENT SURFACE            (INPUT)
!       PRUISP(NPROMM)              - RUISSELLEMENT PROFONDEUR         (INPUT)
!       PFRTHDS(NPROMM)             - FLUX IR SURFACE DESCENDANT       (INPUT)
!       PWPRO(NPROMM)               - RESERVOIR PROFOND                (INPUT)
!       PTCLS(NPROMM)               - TEMPERATURE CLS                  (INPUT)
!       PSNOWH(NPROMM,3)            - RESER/ALBEDO/DENSITE             (INPUT)
!       PTSUR(NPROMM)               - TEMPERATURE SURFACE              (INPUT)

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
!        C. DREVETON

!     Modifications.
!     --------------
!        Original : 92-05-25
!        Modified 94-07-08 by M. Deque (additional diagnostics for sea-ice)
!        Modified 95-04-20 by M. Deque (additional diagnostics)
!        Modified 95-11-22 by M. Deque (run off with ISBA)
!        Modified 96-06    by M. Deque (KTS to KTS+1 dimensions)
!        Modified 96-09-18 by P. Marquet : Changes after unsigned modifs
!        (15R2) of G. Mosdzynski : yomgco,suallo,sugem2,sugco,wrco,cumco
!        Modified 97-04-04 by JPh. Piedelievre (0:KLEVCO dimensions)
!        Modified 97-04-04 by JPh. Piedelievre (Distributed memory)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NPROMM
      USE YOMCST   , ONLY : RTT
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,
     &            FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,
     &            TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL
      USE YOMPHY   , ONLY : LSNV     ,LSOLV

      IMPLICIT LOGICAL (L)


      REAL PSTRDU(NPROMM)
      REAL PSTRTU(NPROMM)
      REAL PSTRDV(NPROMM)
      REAL PSTRTV(NPROMM)
      REAL PFRTH (NPROMM,0:KLEVCO,KTS+1)
      REAL PFRSO (NPROMM,0:KLEVCO,KTS+1)
      REAL PFCLL (NPROMM,KTS+1)
      REAL PFCLN (NPROMM,KTS+1)
      REAL PFCS  (NPROMM,KTS+1)
      REAL PFEVL (NPROMM,KTS+1)
      REAL PFEVN (NPROMM,KTS+1)
      REAL PFPLCL(NPROMM)
      REAL PFPLCN(NPROMM)
      REAL PFPLSL(NPROMM)
      REAL PFPLSN(NPROMM)
      REAL PRUISS(NPROMM)
      REAL PRUISP(NPROMM)
      REAL PFRTHDS(NPROMM)
      REAL PWPRO(NPROMM)
      REAL PTCLS(NPROMM)
      REAL PSNOWH(NPROMM,3)
      REAL PTSUR(NPROMM)

!     CUMUL


      ISTA=KSTA
      IEND=KEND
      IBEG=KSTGLO-1
      DO JROF=ISTA,IEND
        STRSU(IBEG+JROF)=STRSU(IBEG+JROF)+PSTRTU(JROF)*TSTEP
        STRSV(IBEG+JROF)=STRSV(IBEG+JROF)+PSTRTV(JROF)*TSTEP
        IF(LSOLV) THEN
          RUIST(IBEG+JROF)=RUIST(IBEG+JROF)+PRUISP(JROF)*TSTEP
        ELSE
          RUIST(IBEG+JROF)=RUIST(IBEG+JROF)
     &     +(PRUISS(JROF)+PRUISP(JROF))*TSTEP
        ENDIF
        FHUML(IBEG+JROF)=FHUML(IBEG+JROF)
     &   +(PFPLCL(JROF)+PFPLSL(JROF))*TSTEP
        FHUMN(IBEG+JROF)=FHUMN(IBEG+JROF)
     &   +(PFPLCN(JROF)+PFPLSN(JROF))*TSTEP
        FRLDS(IBEG+JROF)=FRLDS(IBEG+JROF)+PFRTHDS(JROF)*TSTEP
        QWPRO(IBEG+JROF)=QWPRO(IBEG+JROF)+PWPRO(JROF)*TSTEP
        IF(LSNV) THEN
          HSNOW(IBEG+JROF)=HSNOW(IBEG+JROF)
     &     +PSNOWH(JROF,1)*TSTEP/PSNOWH(JROF,3)
        ELSE
          HSNOW(JROF)=0.
        ENDIF
        TMAX2(IBEG+JROF)=MAX(TMAX2(IBEG+JROF),PTCLS(JROF))
        TMIN2(IBEG+JROF)=MIN(TMIN2(IBEG+JROF),PTCLS(JROF))
        TSUR2(IBEG+JROF)=TSUR2(IBEG+JROF)+(PTSUR(JROF)-RTT)*TSTEP
        TSTS(IBEG+JROF)=TSTS(IBEG+JROF)+(PTSUR(JROF)-RTT)
     &   *(PTSUR(JROF)-RTT)*TSTEP
        TSFL(IBEG+JROF)=TSFL(IBEG+JROF)+(PTSUR(JROF)-RTT)
     &   *(PFRTH(JROF,KLEVCO,1)+PFCLL(JROF,1)+PFCLN(JROF,1)
     &   +PFCS(JROF,1))*TSTEP
      ENDDO      

      DO JTS=1,KTS+1
        DO JROF=ISTA,IEND
          FCHAS(IBEG+JROF,JTS)=FCHAS(IBEG+JROF,JTS)
     &     +(PFRTH(JROF,KLEVCO,JTS)+PFCLL(JROF,JTS)
     &     + PFCLN(JROF,JTS)+PFCS(JROF,JTS))*TSTEP
          FRSOS(IBEG+JROF,JTS)=FRSOS(IBEG+JROF,JTS)
     &     +PFRSO(JROF,KLEVCO,JTS)*TSTEP
          FHUMS(IBEG+JROF,JTS)=FHUMS(IBEG+JROF,JTS)
     &     +(PFPLCL(JROF)+PFPLCN(JROF)+PFPLSL(JROF)+PFPLSN(JROF)
     &     + PFEVL(JROF,JTS)+PFEVN(JROF,JTS))*TSTEP
          FCHLL(IBEG+JROF,JTS)=FCHLL(IBEG+JROF,JTS)
     &     +PFCLL(JROF,JTS)*TSTEP
          FCHLN(IBEG+JROF,JTS)=FCHLN(IBEG+JROF,JTS)
     &     +PFCLN(JROF,JTS)*TSTEP
          FCHSS(IBEG+JROF,JTS)=FCHSS(IBEG+JROF,JTS)
     &     +PFCS(JROF,JTS)*TSTEP
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CUMCODM
