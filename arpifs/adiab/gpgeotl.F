      SUBROUTINE GPGEOTL(KPROMA,KSTART,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,
     &                  PALPH,PT5,PR5,PLNPR5,PALPH5)

!**** *GPGEOTL* - Computes half and full level geopotential,tangent linear

!     Purpose.
!     --------
!           Computes half and full level geopotential,tangent linear

!**   Interface.
!     ----------
!        *CALL* *GPGEOTL(KPROMA,KSTART,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,PALPH,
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

!*       1.    COMPUTES HALF LEVEL GEOPOTENTIAL.
!              ---------------------------------

      DO JLEV=KFLEV,1,-1
        DO JLON=KSTART,KPROF
          PHI(JLON,JLEV-1)=PHI(JLON,JLEV)
     &     +PR5(JLON,JLEV)*PT5(JLON,JLEV)*PLNPR(JLON,JLEV)
     &     +PR5(JLON,JLEV)*PT(JLON,JLEV)*PLNPR5(JLON,JLEV)
     &     +PR(JLON,JLEV)*PT5(JLON,JLEV)*PLNPR5(JLON,JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTES FULL LEVEL GEOPOTENTIAL.
!              ---------------------------------

      DO JLEV=1,KFLEV
        DO JLON=KSTART,KPROF
          PHIF(JLON,JLEV)=PHI(JLON,JLEV)
     &     +PALPH5(JLON,JLEV)*PR5(JLON,JLEV)*PT(JLON,JLEV)
     &     +PALPH5(JLON,JLEV)*PR(JLON,JLEV)*PT5(JLON,JLEV)
     &     +PALPH(JLON,JLEV)*PR5(JLON,JLEV)*PT5(JLON,JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPGEOTL



