      SUBROUTINE CUMCOSM(KLEVCO,KPROMA,KGL1,KGL2,KTS,
     &    PSTRDU,PSTRTU,PSTRDV,PSTRTV,
     &    PFRTH ,PFRSO ,PFCLL ,PFCLN ,PFCS,
     &    PFEVL ,PFEVN ,
     &    PFPLCL,PFPLCN,PFPLSL,PFPLSN,
     &    PRUISS,PRUISP,PFRTHDS,PWPRO,PTCLS,PSNOWH,PTSUR)

!**** *CUMCOSM* - CUMUL OF COUPLED FIELDS.

!     Purpose.
!     --------
!           DIAGNOSTICS OF PHYSICAL SURFACE FLUXES.

!**   Interface.
!     ----------
!        *CALL* *CUMCOSM*

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KTS                    - NUMBER OF SURFACE TEMPERATURES       (INPUT)

!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS:

!       PSTRDU(KPROMA)                - FLUX "GRAVITY WAVE DRAG" "U".    (INPUT)
!       PSTRTU(KPROMA)                - FLUX TURBULENT DE QTE DE MVT "U".(INPUT)
!       PSTRDV(KPROMA)                - FLUX "GRAVITY WAVE DRAG" "V".    (INPUT)
!       PSTRTV(KPROMA)                - FLUX TURBULENT DE QTE DE MVT "V".(INPUT)
!       PFRTH (KPROMA,0:KLEVCO,KTS+1) - FLUX DE RAYONNEMENT THERMIQUE.   (INPUT)
!       PFRSO (KPROMA,0:KLEVCO,KTS+1) - FLUX DE RAYONNEMENT SOLAIRE.     (INPUT)
!       PFCLL (KPROMA,KTS+1) - FLUX DE CHALEUR LATENTE EAU.     (INPUT)
!       PFCLN (KPROMA,KTS+1) - FLUX DE CHALEUR LATENTE NEIGE    (INPUT)
!       PFCS  (KPROMA,KTS+1) - FLUX DE CHALEUR SENSIBLE         (INPUT)
!       PFEVL (KPROMA,KTS+1) - FLUX D'EVAPORATION EAU           (INPUT)
!       PFEVN (KPROMA,KTS+1) - FLUX D'EVAPORATION NEIGE         (INPUT)
!       PFPLCL(KPROMA)                - PRECIP. CONVECTIVES LIQUIDES.    (INPUT)
!       PFPLCN(KPROMA)                - PRECIP. CONVECTIVES NEIGEUSES.   (INPUT)
!       PFPLSL(KPROMA)                - PRECIP. STRATIFORMES LIQUIDES.   (INPUT)
!       PFPLSN(KPROMA)                - PRECIP. STRATIFORMES NEIGEUSES.  (INPUT)
!       PRUISS(KPROMA)                - RUISSELLEMENT SURFACE            (INPUT)
!       PRUISP(KPROMA)                - RUISSELLEMENT PROFONDEUR         (INPUT)
!       PFRTHDS(KPROMA)               - FLUX IR SURFACE DESCENDANT       (INPUT)
!       PWPRO(KPROMA)                 - RESERVOIR PROFOND                (INPUT)
!       PTCLS(KPROMA)                 - TEMPERATURE CLS                  (INPUT)
!       PSNOWH(KPROMA,3)              - RESER/ALBEDO/DENSITE             (INPUT)
!       PTSUR(KPROMA)                 - TEMPERATURE SURFACE              (INPUT)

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
!        Modified 97-05-05 by JPh. Piedelievre (0:NFLEVG dimensions)
!        Modified 97-05-05 by JPh. Piedelievre (Distributed Memory)
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RTT
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,
     &            FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,
     &            TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL
      USE YOMPHY   , ONLY : LSNV     ,LSOLV
      USE YOMSC2   , ONLY : NSTABUF

      IMPLICIT LOGICAL (L)


      REAL PSTRDU(KPROMA)
      REAL PSTRTU(KPROMA)
      REAL PSTRDV(KPROMA)
      REAL PSTRTV(KPROMA)
      REAL PFRTH (KPROMA,0:KLEVCO,KTS+1)
      REAL PFRSO (KPROMA,0:KLEVCO,KTS+1)
      REAL PFCLL (KPROMA,KTS+1)
      REAL PFCLN (KPROMA,KTS+1)
      REAL PFCS  (KPROMA,KTS+1)
      REAL PFEVL (KPROMA,KTS+1)
      REAL PFEVN (KPROMA,KTS+1)
      REAL PFPLCL(KPROMA)
      REAL PFPLCN(KPROMA)
      REAL PFPLSL(KPROMA)
      REAL PFPLSN(KPROMA)
      REAL PRUISS(KPROMA)
      REAL PRUISP(KPROMA)
      REAL PFRTHDS(KPROMA)
      REAL PWPRO(KPROMA)
      REAL PTCLS(KPROMA)
      REAL PSNOWH(KPROMA,3)
      REAL PTSUR(KPROMA)

!     CUMUL


      DO JGL=KGL1,KGL2
        DO JLON=1,NLOEN(JGL)
          IROF=NSTABUF(JGL)+JLON
          JL=NSTAGP(JGL)+JLON
          STRSU(JL)=STRSU(JL)+PSTRTU(IROF)*TSTEP
          STRSV(JL)=STRSV(JL)+PSTRTV(IROF)*TSTEP
          IF(LSOLV) THEN
            RUIST(JL)=RUIST(JL)+PRUISP(IROF)*TSTEP
          ELSE
            RUIST(JL)=RUIST(JL)+(PRUISS(IROF)+PRUISP(IROF))*TSTEP
          ENDIF
          FHUML(JL)=FHUML(JL)+(PFPLCL(IROF)+PFPLSL(IROF))*TSTEP
          FHUMN(JL)=FHUMN(JL)+(PFPLCN(IROF)+PFPLSN(IROF))*TSTEP
          FRLDS(JL)=FRLDS(JL)+PFRTHDS(IROF)*TSTEP
          QWPRO(JL)=QWPRO(JL)+PWPRO(IROF)*TSTEP
          IF (LSNV) THEN
            HSNOW(JL)=HSNOW(JL)+PSNOWH(IROF,1)*TSTEP/PSNOWH(IROF,3)
          ELSE
            HSNOW(JL)=0.
          ENDIF
          TMAX2(JL)=MAX(TMAX2(JL),PTCLS(IROF))
          TMIN2(JL)=MIN(TMIN2(JL),PTCLS(IROF))
          TSUR2(JL)=TSUR2(JL)+(PTSUR(IROF)-RTT)*TSTEP
          TSTS(JL)=TSTS(JL)+(PTSUR(IROF)-RTT)*(PTSUR(IROF)-RTT)*TSTEP
          TSFL(JL)=TSFL(JL)+(PTSUR(IROF)-RTT)*
     &    (PFRTH(IROF,KLEVCO,1)+PFCLL(IROF,1)+
     &     PFCLN(IROF,1)+PFCS(IROF,1))*TSTEP
        ENDDO
      ENDDO
      DO JTS=1,KTS+1
        DO JGL=KGL1,KGL2
          DO JLON=1,NLOEN(JGL)
            IROF=NSTABUF(JGL)+JLON
            JL=NSTAGP(JGL)+JLON
            FCHAS(JL,JTS)=FCHAS(JL,JTS)+
     &       (PFRTH(IROF,KLEVCO,JTS)+PFCLL(IROF,JTS)+
     &       PFCLN(IROF,JTS)+PFCS(IROF,JTS))*TSTEP
            FRSOS(JL,JTS)=FRSOS(JL,JTS)+
     &       PFRSO(IROF,KLEVCO,JTS)*TSTEP
            FHUMS(JL,JTS)=FHUMS(JL,JTS)+
     &       (PFPLCL(IROF)+PFPLCN(IROF)+PFPLSL(IROF)+PFPLSN(IROF)+
     &       PFEVL(IROF,JTS)+PFEVN(IROF,JTS))*TSTEP
            FCHLL(JL,JTS)=FCHLL(JL,JTS)+
     &       PFCLL(IROF,JTS)*TSTEP
            FCHLN(JL,JTS)=FCHLN(JL,JTS)+
     &       PFCLN(IROF,JTS)*TSTEP
            FCHSS(JL,JTS)=FCHSS(JL,JTS)+
     &       PFCS(IROF,JTS)*TSTEP
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CUMCOSM
