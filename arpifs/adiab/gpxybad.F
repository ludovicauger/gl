      SUBROUTINE GPXYBAD(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVC,
     &                   PRES,PDELP,PRDELP,PLNPR,PALPH,PRTGR,
     &                   PRPRE,PRPP,
     &                   PRES5,PDELP5,PRDELP5,PLNPR5,PRPRE5,PRPP5)

!**** *GPXYBAD* - Computes auxillary arrays, adjoint

!     Purpose.
!     --------
!           COMPUTES AUXILLARY ARRAYS RELATED TO THE HYBRID COORDINATE
!           ,ADJOINT

!**   Interface.
!     ----------
!        *CALL* *GPXYBAD(...)*

!        Explicit arguments :
!        --------------------
!     KPROMA                 : DIMENSIONING
!     KPROF                  : DEPTH OF WORK
!     KFLEV                  : VERT. DIMENSIONING
!     PVDELB(KPROMA,0:KFLEV) : RELATED TO VERT. COORDINATE
!     PVC   (KPROMA,0:KFLEV) :  "     "      "     "    "
!     PRES (KPROF,0:KFLEV)  : HALF LEVEL PRESSURE                (INPUT)
!     PDELP (KPROF,KFLEV)   : PRESSURE DIFFERENCE ACROSS LAYERS  (OUTPUT)
!     PRDELP(KPROF,KFLEV)   : THEIR INVERSE                      (OUTPUT)
!     PLNPR (KPROF,KFLEV)   : LOGARITHM OF RATIO OF PRESSURE     (OUTPUT)
!     PALPH (KPROF,KFLEV)   : COEFFICIENTS OF THE HYDROSTATICS   (OUTPUT)
!     PRTGR (KPROF,KFLEV)   : FOR PRES. GRAD. TERM AND ENE. CONV.(OUTPUT)
!     PRPRE (KPROF,KFLEV)   : INVERSE OF PRESSURE                (OUTPUT)
!     PRPP  (KPROF,KFLEV)   : INVERSE OF P(j) * P(j-1)           (OUTPUT)
!     PRES5(KPROF,0:KFLEV)  : HALF LEVEL PRESSURE                (INPUT-T)
!     PDELP5(KPROF,KFLEV)   : PRESSURE DIFFERENCE ACROSS LAYERS  (INPUT-T)
!     PRDELP5(KPROF,KFLEV)  : THEIR INVERSE                      (INPUT-T)
!     PLNPR5(KPROF,KFLEV)   : LOGARITHM OF RATIO OF PRESSURE     (INPUT-T)
!     PRPRE5(KPROF,KFLEV)   : INVERSE OF PRESSURE                (INPUT-T)
!     PRPP5 (KPROF,KFLEV)   : INVERSE OF P(j) * P(j-1)           (INPUT-T)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.      None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : 89-12-12
!        J.N Thepaut: 92-04-08 . loop indexes (IO scheme)
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!     ------------------------------------------------------------------

      USE YOMDYN   , ONLY : NDLNPR

      IMPLICIT LOGICAL (L)


      REAL PRES(KPROMA,0:KFLEV)
      REAL PVDELB(KFLEV),PVC(KFLEV)
      REAL PDELP(KPROMA,KFLEV),PRDELP(KPROMA,KFLEV)
      REAL PLNPR(KPROMA,KFLEV),PALPH (KPROMA,KFLEV)
      REAL PRTGR(KPROMA,KFLEV)
      REAL PRPRE(KPROMA,KFLEV),PRPP  (KPROMA,KFLEV)
      REAL PRES5(KPROMA,0:KFLEV)
      REAL PDELP5(KPROMA,KFLEV),PRDELP5(KPROMA,KFLEV)
      REAL PLNPR5(KPROMA,KFLEV)
      REAL PRPRE5(KPROMA,KFLEV),PRPP5 (KPROMA,KFLEV)
!     ------------------------------------------------------------------

!*       0.    Level to begin normal computations
!              ----------------------------------

      ZTOPPRES=0.1
      IF(PRES5(KSTART,0).LE.ZTOPPRES)THEN
        IFIRST=2
      ELSE
        IFIRST=1
        DO JLON=KSTART,KPROF
          IF(PRES5(JLON,0).LE.ZTOPPRES)THEN
            IFIRST=2
            GOTO 11
          ENDIF
        ENDDO
 11     CONTINUE
      ENDIF
!     ------------------------------------------------------------------

!*       1.    COMPUTES EVERYTHING.
!              --------------------


      IF(NDLNPR.EQ.0)THEN

        DO JLEV=1,IFIRST-1
          DO JLON=KSTART,KPROF
            PRES (JLON,JLEV)=PRES (JLON,JLEV)-(PRPRE5(JLON,JLEV)
     &       *PRPRE5(JLON,JLEV)/ZTOPPRES)*PRPP (JLON,JLEV)
            PRPP (JLON,JLEV)=0.
            PRES (JLON,JLEV)=PRES (JLON,JLEV)-PRPRE5(JLON,JLEV)
     &       *PRPRE5(JLON,JLEV)*PRPRE(JLON,JLEV)
            PRPRE(JLON,JLEV)=0.
            PRDELP(JLON,JLEV)=PRDELP(JLON,JLEV)+PVDELB(JLEV)
     &       *PRTGR(JLON,JLEV)
            PRTGR(JLON,JLEV)=0.
            PALPH (JLON,JLEV)=0.
            PRES(JLON,1)=PRES(JLON,JLEV)+1./PRES5(JLON,JLEV)*
     &       PLNPR (JLON,JLEV)
            PLNPR (JLON,JLEV)=0.
            PDELP(JLON,JLEV)=PDELP(JLON,JLEV)+(-1./PDELP5(JLON,JLEV)**
     &       2)*
     &       PRDELP(JLON,JLEV)
            PRDELP(JLON,JLEV)=0.
            PRES(JLON,JLEV)=PRES(JLON,JLEV)+PDELP(JLON,JLEV)
            PRES(JLON,JLEV-1)=PRES(JLON,JLEV-1)-PDELP(JLON,JLEV)
            PDELP(JLON,JLEV)=0.
          ENDDO
        ENDDO

        DO JLEV=KFLEV,IFIRST,-1
          DO JLON=KSTART,KPROF
            PRES(JLON,JLEV  )= PRES(JLON,JLEV)-PRPRE5(JLON,JLEV)
     &       *PRPRE5(JLON,JLEV)*PRPRE(JLON,JLEV)
            PRPRE(JLON,JLEV  )=0.

            PLNPR(JLON,JLEV  )=PLNPR(JLON,JLEV)+PRDELP5(JLON,JLEV)**2*
     &       PVC(JLEV)*PRTGR(JLON,JLEV)
            PRDELP(JLON,JLEV )=PRDELP(JLON,JLEV)+(2.*PRDELP5(JLON,JLEV)
     &       *PLNPR5(JLON,JLEV)*PVC(JLEV)+PVDELB(JLEV))
     &       *PRTGR(JLON,JLEV)
            PRTGR(JLON,JLEV)=0.

            PLNPR(JLON,JLEV)=PLNPR(JLON,JLEV)-PRES5(JLON,JLEV-1)*
     &       PRDELP5(JLON,JLEV)*PALPH(JLON,JLEV)
            PRDELP(JLON,JLEV)=PRDELP(JLON,JLEV)-PRES5(JLON,JLEV-1)*
     &       PLNPR5(JLON,JLEV)*PALPH(JLON,JLEV)
            PRES(JLON,JLEV-1)=PRES(JLON,JLEV-1)-PRDELP5(JLON,JLEV)*
     &       PLNPR5(JLON,JLEV)*PALPH(JLON,JLEV)
            PALPH(JLON,JLEV)=0.

            PRES(JLON,JLEV)=PRES(JLON,JLEV)+PLNPR(JLON,JLEV)/
     &       PRES5(JLON,JLEV)
            PRES(JLON,JLEV-1)=PRES(JLON,JLEV-1)-PLNPR(JLON,JLEV)/
     &       PRES5(JLON,JLEV-1)
            PLNPR(JLON,JLEV)=0.

            PRES(JLON,JLEV  )= PRES (JLON,JLEV)-PRPP5(JLON,JLEV)
     &       *PRPRE5(JLON,JLEV  )*PRPP (JLON,JLEV)
            PRES(JLON,JLEV-1)= PRES (JLON,JLEV-1)-PRPP5(JLON,JLEV)
     &       *PRPRE5(JLON,JLEV-1)*PRPP (JLON,JLEV)
            PRPP (JLON,JLEV  )=0.

            PDELP(JLON,JLEV)=PDELP(JLON,JLEV)+(-1./PDELP5(JLON,JLEV)**
     &       2)*
     &       PRDELP(JLON,JLEV)
            PRDELP(JLON,JLEV)=0.

            PRES(JLON,JLEV)=PRES(JLON,JLEV)+PDELP(JLON,JLEV)
            PRES(JLON,JLEV-1)=PRES(JLON,JLEV-1)-PDELP(JLON,JLEV)
            PDELP(JLON,JLEV)=0.
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1)THEN

        DO JLEV=IFIRST-1,1,-1
          DO JLON=KPROF,KSTART,-1
            PRDELP (JLON,JLEV)=PRDELP (JLON,JLEV)+
     &          2.*PLNPR5(JLON,JLEV)**2 *PRDELP5(JLON,JLEV)
     &         *PRPP  (JLON,JLEV)
            PLNPR (JLON,JLEV)=PLNPR (JLON,JLEV)+
     &          2.*PLNPR5(JLON,JLEV)*PRDELP5(JLON,JLEV)**2
     &         *PRPP  (JLON,JLEV)
            PRPP  (JLON,JLEV)=0.
            PRES(JLON,1)=PRES(JLON,1)-1./(PRES5(JLON,1))**2 *
     &         PRPRE (JLON,JLEV)
            PRPRE (JLON,JLEV)=0.
            PRDELP (JLON,JLEV)=PRDELP (JLON,JLEV)+PVDELB(JLEV)*
     &         PRTGR (JLON,JLEV)
            PRTGR (JLON,JLEV)=0.
            PALPH (JLON,JLEV)=0.
            PLNPR (JLON,JLEV)=0.
            PDELP(JLON,JLEV)=PDELP(JLON,JLEV)-1./(PDELP5(JLON,JLEV))**2
     &         *PRDELP (JLON,JLEV)
            PRDELP (JLON,JLEV)=0.
            PRES(JLON,JLEV)=PRES(JLON,JLEV)+PDELP (JLON,JLEV)
            PDELP (JLON,JLEV)=0.
          ENDDO
        ENDDO

        DO JLEV=KFLEV,IFIRST,-1
          DO JLON=KPROF,KSTART,-1
            PRES(JLON,JLEV)=PRES(JLON,JLEV)-1./(PRES5(JLON,JLEV))**2
     &         * PRPRE (JLON,JLEV)
            PRPRE (JLON,JLEV)=0.
            PRDELP (JLON,JLEV)=PRDELP (JLON,JLEV)+
     &                  (PVDELB(JLEV)+PVC(JLEV)*PLNPR5(JLON,JLEV)*
     &                  PRDELP5(JLON,JLEV)) * PRTGR (JLON,JLEV)
            PLNPR (JLON,JLEV)=PLNPR (JLON,JLEV)+
     &         PRDELP5(JLON,JLEV)**2 *PVC(JLEV)*PRTGR (JLON,JLEV)
            PRDELP (JLON,JLEV)=PRDELP (JLON,JLEV)+
     &         PRDELP5(JLON,JLEV)*PVC(JLEV)*PLNPR5(JLON,JLEV)
     &        *PRTGR (JLON,JLEV)
            PRTGR (JLON,JLEV)=0.
            PLNPR (JLON,JLEV)=PLNPR (JLON,JLEV)
     &         -PRES5(JLON,JLEV-1)*PRDELP5(JLON,JLEV)*PALPH (JLON,JLEV)
            PRDELP (JLON,JLEV)=PRDELP (JLON,JLEV)
     &         -PRES5(JLON,JLEV-1)*PLNPR5(JLON,JLEV)*PALPH (JLON,JLEV)
            PRES (JLON,JLEV-1)=PRES (JLON,JLEV-1)
     &         -PRDELP5(JLON,JLEV)*PLNPR5(JLON,JLEV)*PALPH (JLON,JLEV)
            PALPH (JLON,JLEV)=0.
            PDELP(JLON,JLEV)=PDELP(JLON,JLEV)+
     &         SQRT(PRPP5(JLON,JLEV)) *PLNPR (JLON,JLEV)
            PRPP(JLON,JLEV)=PRPP(JLON,JLEV)+
     &         SQRT(PRPP5(JLON,JLEV)) *.5*PDELP5(JLON,JLEV)/
     &         PRPP5(JLON,JLEV)*PLNPR (JLON,JLEV)
            PLNPR (JLON,JLEV)=0.
            PRES (JLON,JLEV)=PRES (JLON,JLEV)
     &         -1./(PRES5(JLON,JLEV)*PRES5(JLON,JLEV-1))**2 *
     &         PRES5(JLON,JLEV-1)*PRPP  (JLON,JLEV)
            PRES (JLON,JLEV-1)=PRES (JLON,JLEV-1)
     &         -1./(PRES5(JLON,JLEV)*PRES5(JLON,JLEV-1))**2 *
     &         PRES5(JLON,JLEV)*PRPP  (JLON,JLEV)
            PRPP  (JLON,JLEV)=0.
            PDELP(JLON,JLEV)=PDELP(JLON,JLEV)
     &         -1./(PDELP5(JLON,JLEV))**2 *PRDELP (JLON,JLEV)
            PRDELP (JLON,JLEV)=0.
            PRES(JLON,JLEV  )=PRES(JLON,JLEV  )+PDELP (JLON,JLEV)
            PRES(JLON,JLEV-1)=PRES(JLON,JLEV-1)-PDELP (JLON,JLEV)
            PDELP (JLON,JLEV)=0.
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPXYBAD
