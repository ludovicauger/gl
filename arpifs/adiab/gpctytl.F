      SUBROUTINE GPCTYTL(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVBH
     &  ,PU,PV,PD
     &  ,PDELP,PRDELP,PLNPR,PALPH,PRTGR,PSPL,PSPM
     &  ,PEVEL,PVVEL,PSDIV,PDIVDP
     &  ,PU5,PV5,PD5
     &  ,PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,PSPL5,PSPM5
     &  ,PSDIV5)

!**** *GPCTYTL* - Computes vertical velocities, tangent linear

!     Purpose.
!     --------
!           COMPUTES VERTICAL VELOCITIES,TANGENT LINEAR

!**   Interface.
!     ----------
!        *CALL* *GPCTYTL(...

!        Explicit arguments :
!        --------------------
!     KPROMA                 : DIMENSIONING
!     KSTART                 : START OF THE PACKET
!     KPROF                  : DEPTH OF WORK
!     KFLEV                  : VERT. DIMENSIONING
!     PVDELB(KFLEV)          : RELATED TO VERT. COORDINATE
!     PVBH  (0:KFLEV)        :  "     "      "     "    "
!     PU(KPROMA,KFLEV)     :  CONTRAVARIANT U COMPONENT OF THE WIND
!     PV(KPROMA,KFLEV)     :  CONTRAVARIANT V COMPONENT OF THE WIND
!     PD(KPROMA,KFLEV)     :  DIVERGENCE OF THE WIND
!     PDELP(KPROMA,KFLEV)   :  PRESSURE DIFFERENCE ACROSS LAYERS
!     PRDELP(KPROMA,KFLEV)  :  THEIR INVERSE
!     PLNPR(KPROMA,KFLEV)   :  LOG OF RATIO OF PRESSURE
!     PALPH(KPROMA,KFLEV)   :  FOR HYDROSTATICS
!     PRTGR(KPROMA,KFLEV)   :  FOR PRES. GRAD. TERM AND ENE. CONV.
!     PSPL(KPROMA)          :  COVARIANT E-O DERIVATIVE
!     PSPM(KPROMA)          :  COVARIANT N-S DERIVATIVE
!     PEVEL(KPROMA,0:KFLEV) :  ETADOT DP/DETA
!     PVVEL(KPROMA,KFLEV)   :  (W/P)
!     PSDIV(KPROMA,0:KFLEV) :  SUM OF DIVERGENCE
!     PDIVDP(KPROMA,KFLEV) : DIVERGENCE (V x DELTA P)

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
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
!     ------------------------------------------------------------------


      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------
      REAL PVDELB(KFLEV)
      REAL PVBH(0:KFLEV)
      REAL PU(KPROMA,KFLEV)
      REAL PV(KPROMA,KFLEV)
      REAL PD(KPROMA,KFLEV)
      REAL PDELP(KPROMA,KFLEV)
      REAL PRDELP(KPROMA,KFLEV)
      REAL PLNPR(KPROMA,KFLEV)
      REAL PALPH(KPROMA,KFLEV)
      REAL PRTGR(KPROMA,KFLEV)
      REAL PSPL(KPROMA)
      REAL PSPM(KPROMA)
      REAL PEVEL(KPROMA,0:KFLEV)
      REAL PVVEL(KPROMA,KFLEV)
      REAL PSDIV(KPROMA,0:KFLEV)
      REAL PDIVDP(KPROMA,KFLEV)
!     ------------------------------------------------------------------
      REAL PU5(KPROMA,KFLEV)
      REAL PV5(KPROMA,KFLEV)
      REAL PD5(KPROMA,KFLEV)
      REAL PDELP5(KPROMA,KFLEV)
      REAL PRDELP5(KPROMA,KFLEV)
      REAL PLNPR5(KPROMA,KFLEV)
      REAL PALPH5(KPROMA,KFLEV)
      REAL PRTGR5(KPROMA,KFLEV)
      REAL PSPL5(KPROMA)
      REAL PSPM5(KPROMA)
      REAL PSDIV5(KPROMA,0:KFLEV)

!     ------------------------------------------------------------------
!     === LOCAL ARRAYS ===
!          ZVP(KPROMA,KFLEV)     : V.GRAD(PS)
      REAL ZVP(KPROMA,KFLEV)
      REAL ZVP5(KPROMA,KFLEV)
!     ------------------------------------------------------------------

!*      51.    COMPUTES V.GRAD(PS).TRAJECTORY
!              --------------------

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZVP5(JROF,JLEV)= PU5(JROF,JLEV)*PSPL5(JROF)
     &     +PV5(JROF,JLEV)*PSPM5(JROF)
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*      1.    COMPUTES V.GRAD(PS).
!              --------------------

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZVP(JROF,JLEV)= PU(JROF,JLEV)*PSPL5(JROF)
     &     +PU5(JROF,JLEV)*PSPL(JROF)
     &     +PV(JROF,JLEV)*PSPM5(JROF)
     &     +PV5(JROF,JLEV)*PSPM(JROF)
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*       2.    SUM DIVERGENCE.
!              ---------------

      DO JROF=KSTART,KPROF
        PSDIV(JROF,0)=0.
      ENDDO

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PDIVDP(JROF,JLEV)= PD(JROF,JLEV)*PDELP5(JROF,JLEV)
     &     +PD5(JROF,JLEV)*PDELP(JROF,JLEV)
     &     +PVDELB(JLEV)*ZVP(JROF,JLEV)
          PSDIV (JROF,JLEV)= PSDIV(JROF,JLEV-1)+PDIVDP(JROF,JLEV)
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*       3.    ETADOT DP/DETA.
!              ---------------

      DO JLEV=1,KFLEV-1
        DO JROF=KSTART,KPROF
          PEVEL(JROF,JLEV)=PVBH(JLEV)*PSDIV(JROF,KFLEV)-PSDIV(JROF,JLEV)
        ENDDO
      ENDDO
      DO JROF=KSTART,KPROF
        PEVEL(JROF,0    )=0.
        PEVEL(JROF,KFLEV)=0.
      ENDDO
!     ------------------------------------------------------------------

!*       4.    W/P.
!              ----

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PVVEL(JROF,JLEV)=+PRTGR(JROF,JLEV)*ZVP5(JROF,JLEV)
     &     +PRTGR5(JROF,JLEV)*ZVP(JROF,JLEV)
     &     -PRDELP5(JROF,JLEV)*PSDIV5(JROF,JLEV-1)*PLNPR(JROF,JLEV)
     &     -PRDELP5(JROF,JLEV)*PSDIV(JROF,JLEV-1)*PLNPR5(JROF,JLEV)
     &     -PRDELP(JROF,JLEV)*PSDIV5(JROF,JLEV-1)*PLNPR5(JROF,JLEV)
     &     -PRDELP5(JROF,JLEV)*PALPH5(JROF,JLEV)*PVDELB(JLEV)*ZVP(JROF,
     &  JLEV)
     &     -PRDELP5(JROF,JLEV)*PALPH(JROF,JLEV)*PVDELB(JLEV)*ZVP5(JROF,
     &  JLEV)
     &     -PRDELP(JROF,JLEV)*PALPH5(JROF,JLEV)*PVDELB(JLEV)*ZVP5(JROF,
     &  JLEV)
     &     -PALPH5(JROF,JLEV)*PD(JROF,JLEV)
     &     -PALPH(JROF,JLEV)*PD5(JROF,JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPCTYTL

