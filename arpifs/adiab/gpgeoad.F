      SUBROUTINE GPGEOAD(KPROMA,KSTART,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,
     &                  PALPH,PT5,PR5,PLNPR5,PALPH5)

!**** *GPGEOAD* - Computes half and full level geopotential,adjoint

!     Purpose.
!     --------
!           Computes half and full level geopotential, adjoint

!**   Interface.
!     ----------
!        *CALL* *GPGEOAD(KPROMA,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,PALPH,
!                       PT5,PR5,PLNPR5,PALPH5)

!        Explicit arguments :
!        --------------------
!           KPROMA : horiz. dimensioning
!           KSTART :  start of the packet
!           KPROF  : depth of work
!           KFLEV  : number of levels
!           PHI(KPROMA,0:KFLEV)   HALF LEVEL GEOPOTENTIAL    (output)
!           PHIF(KPROMA,KFLEV)    FULL LEVEL GEOPOTENTIAL    (output)
!           PT(KPROMA,KFLEV)     TEMPERATURE                 (input)
!           PR(KPROMA,KFLEV)      R                          ( input)
!           PLNPR(KPROMA,KFLEV)   LOG OF RATIO OF PRESSURE   (input)
!           PALPH(KPROMA,KFLEV)   HYDROSTATICS               (input)
!           PT5(KPROMA,KFLEV)     TEMPERATURE                (input-t)
!           PR5(KPROMA,KFLEV)      R                         (input-t)
!           PLNPR5(KPROMA,KFLEV)   LOG OF RATIO OF PRESSURE  (input-t)
!           PALPH5(KPROMA,KFLEV)   HYDROSTATICS              (input-t)

!        Implicit arguments :    None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : 89-12-12
!        modification: 92-04-10 loop indexes
!     ------------------------------------------------------------------
      IMPLICIT LOGICAL (L)
      REAL PHI(KPROMA,0:KFLEV)
      REAL PHIF(KPROMA,KFLEV)
      REAL PT(KPROMA,KFLEV)
      REAL PR(KPROMA,KFLEV)
      REAL PLNPR(KPROMA,KFLEV)
      REAL PALPH(KPROMA,KFLEV)
!     ------------------------------------------------------------------
      REAL PT5(KPROMA,KFLEV)
      REAL PR5(KPROMA,KFLEV)
      REAL PLNPR5(KPROMA,KFLEV)
      REAL PALPH5(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       2.    COMPUTES FULL LEVEL GEOPOTENTIAL.
!              ---------------------------------

      DO JLEV=1,KFLEV
        DO JLON=KSTART,KPROF
          PALPH(JLON,JLEV)=PALPH(JLON,JLEV)+PR5(JLON,JLEV)*
     &     PT5(JLON,JLEV)*PHIF(JLON,JLEV)
          PR(JLON,JLEV)=PR(JLON,JLEV)+PALPH5(JLON,JLEV)*
     &     PT5(JLON,JLEV)*PHIF(JLON,JLEV)
          PT(JLON,JLEV)=PT(JLON,JLEV)+PALPH5(JLON,JLEV)*
     &     PR5(JLON,JLEV)*PHIF(JLON,JLEV)
          PHI(JLON,JLEV)=PHI(JLON,JLEV)+PHIF(JLON,JLEV)
          PHIF(JLON,JLEV)=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL GEOPOTENTIAL.
!              ---------------------------------

      DO JLEV=1,KFLEV
        DO JLON=KSTART,KPROF
          PR(JLON,JLEV)=PR(JLON,JLEV)+PLNPR5(JLON,JLEV)*
     &     PT5(JLON,JLEV)*PHI(JLON,JLEV-1)
          PT(JLON,JLEV)=PT(JLON,JLEV)+PLNPR5(JLON,JLEV)*
     &     PR5(JLON,JLEV)*PHI(JLON,JLEV-1)
          PLNPR(JLON,JLEV)=PLNPR(JLON,JLEV)+PR5(JLON,JLEV)*
     &     PT5(JLON,JLEV)*PHI(JLON,JLEV-1)
          PHI(JLON,JLEV)=PHI(JLON,JLEV)+PHI(JLON,JLEV- 1)
          PHI(JLON,JLEV-1)=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPGEOAD


