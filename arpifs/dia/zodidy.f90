      SUBROUTINE ZODIDY(KPROMA,KSTART,KPROF,KFLEV,KGL1,KGL2,KSTABUF
     &                 ,PGM,PEVEL,PVVEL,PRESF,PKENE
     &                 ,PDIV,PRDELP)


      USE YOMDIM   , ONLY : NSMAX
      USE YOMCST   , ONLY : RA
      USE YOMDYN   , ONLY : TSTEP    ,VMXPLA
      USE YOMGEM   , ONLY : NLOEN
      USE YOMZDI   , ONLY : AMAWIN   ,AMAVVL   ,AMACSH   ,AMACSV   ,
     &            AMACSD   ,NMAWIN   ,NMAVVL   ,NMACSH   ,NMACSV   ,
     &            NMACSD

#ifdef DOC

!**** *ZODIDY* - ZONAL DIAGNOSTICS OF DYNAMICAL FIELDS

!     Purpose: ZONAL DIAGNOSTICS OF DYNAMICAL FIELDS.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ZODIDY(KPROMA,KSTART,KPROF,KFLEV,KGL1,KGL2,KSTABUF
!                      ,PGM,PEVEL,PVVEL,PRESF,PKENE
!                      ,PDIV,PRDELP)

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KSTART to KPROF        - DEPTH OF WORK                        (INPUT)
!       KFLEV                  - NUMBER OF MODEL LEVELS               (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KSTABUF                - KSTABUF(JGL): FOR LATITUDE JGL       (INPUT)
!                                (JLON=0,JGL) <-> (JROF=KSTABUF(JGL)).
!       PGM   (KPROMA)         - MAP FACTOR.                          (INPUT)
!       PEVEL (KPROMA,0:KFLEV) - (ETADOT) DP/DETA ON HALF LAYERS.     (INPUT)
!       PVVEL (KPROMA,KFLEV)   - (W/P) VERT. VEL. DIVIDED BY PRESSURE (INPUT)
!       PRESF (KPROMA,KFLEV)   - FULL LEVEL PRESSURE                  (INPUT)
!       PKENE (KPROMA,KFLEV)   - KINETIC ENERGY PER UNIT MASS         (INPUT)
!       PDIV  (KPROMA,KFLEV)   - DIVERGENCE.                          (INPUT)
!       PRDELP(KPROMA,KFLEV)   - 1/(DELTA P)                          (INPUT)

!        Implicit arguments :   The grid-point arrays of the model.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by CPG.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified Michel Deque 91-03-31 (Abort when too strong velocity)
!        Modified by K. YESSAD 03/03/1992.
!        Modified by C.Dreveton 92-05-25
!        Modified by K. YESSAD 93-12-31: adding stability conditions.
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)

!      INPUT:
      INTEGER KSTABUF(KGL1:KGL2)
      REAL PGM    (KPROMA)
      REAL PEVEL  (KPROMA,0:KFLEV)
      REAL PVVEL  (KPROMA,KFLEV)
      REAL PRESF  (KPROMA,KFLEV)
      REAL PKENE  (KPROMA,KFLEV)
      REAL PDIV   (KPROMA,KFLEV)
      REAL PRDELP (KPROMA,KFLEV)
!      LOCAL:
      REAL ZMAVVL (KPROMA,KFLEV)
      REAL ZMACSH (KPROMA,KFLEV)
      REAL ZMACSV (KPROMA,KFLEV)
      REAL ZMACSD (KPROMA,KFLEV)

!     1. COMPUTES AUXILLARY ARRAYS:


      Z1=(TSTEP/RA)*SQRT(REAL(NSMAX*(NSMAX+1)))
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZMAVVL(JROF,JLEV)=PVVEL(JROF,JLEV)*PRESF(JROF,JLEV)
          ZMACSH(JROF,JLEV)=SQRT(2.*PGM(JROF)*PGM(JROF)*PKENE(JROF,
     &     JLEV))*Z1
          ZEVELF=0.5*(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))
          ZMACSV(JROF,JLEV)=ABS(ZEVELF*PRDELP(JROF,JLEV))*TSTEP
          ZDELWF=PEVEL(JROF,JLEV)-PEVEL(JROF,JLEV-1)
          ZMACSD(JROF,JLEV)
     &     =ABS(PDIV(JROF,JLEV)+ZDELWF*PRDELP(JROF,JLEV))*TSTEP
        ENDDO
      ENDDO

!     2: ZONAL DIAGNOSTICS:


      DO JGL=KGL1,KGL2
        DO JLEV=1,KFLEV

          IROFWIN=ISMAX(NLOEN(JGL),PKENE(KSTABUF(JGL)+1,JLEV),1)
     &     +KSTABUF(JGL)
          AMAWIN(JLEV,JGL)=SQRT(2.*PKENE(IROFWIN,JLEV))
          NMAWIN(JLEV,JGL)=IROFWIN-KSTABUF(JGL)
          IF (AMAWIN(JLEV,JGL).GT.VMXPLA) THEN
            CALL ABOR1(' ERROR: VMAX TOO HIGH.')
          ENDIF

          IROFVVL=ISAMAX(NLOEN(JGL),ZMAVVL(KSTABUF(JGL)+1,JLEV),1)
     &     +KSTABUF(JGL)
          AMAVVL(JLEV,JGL)=ABS(ZMAVVL(IROFVVL,JLEV))
          NMAVVL(JLEV,JGL)=IROFVVL-KSTABUF(JGL)

          IROFCSH=ISAMAX(NLOEN(JGL),ZMACSH(KSTABUF(JGL)+1,JLEV),1)
     &     +KSTABUF(JGL)
          AMACSH(JLEV,JGL)=ABS(ZMACSH(IROFCSH,JLEV))
          NMACSH(JLEV,JGL)=IROFCSH-KSTABUF(JGL)

          IROFCSV=ISAMAX(NLOEN(JGL),ZMACSV(KSTABUF(JGL)+1,JLEV),1)
     &     +KSTABUF(JGL)
          AMACSV(JLEV,JGL)=ABS(ZMACSV(IROFCSV,JLEV))
          NMACSV(JLEV,JGL)=IROFCSV-KSTABUF(JGL)

          IROFCSD=ISAMAX(NLOEN(JGL),ZMACSD(KSTABUF(JGL)+1,JLEV),1)
     &     +KSTABUF(JGL)
          AMACSD(JLEV,JGL)=ABS(ZMACSD(IROFCSD,JLEV))
          NMACSD(JLEV,JGL)=IROFCSD-KSTABUF(JGL)

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ZODIDY
