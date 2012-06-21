      SUBROUTINE GPTET(KPROMA,KSTART,KPROF,KFLEV,PRESF,PT,PKAP,PTETA)

!**** *GPTET* - COMPUTES POTENTIAL TEMPERATURE

!     PURPOSE.
!     --------
!           COMPUTES POTENTIAL TEMPERATURE

!**   INTERFACE.
!     ----------
!        *CALL* *GPTET(KPROMA,KSTART,KPROF,KFLEV,PRESF,PT,PKAP,PTETA)*

!        EXPLICIT ARGUMENTS :
!        --------------------

!         KPROMA                - HORIZONTAL DIMENSIONS          (INPUT)
!         KSTART to KPROF       - DEPTH OF WORK                  (INPUT)
!         KFLEV                 - NUMBER OF MODEL LEVELS         (INPUT)
!         PRESF(KPROMA,KFLEV)   - FULL LEVEL PRESSURE            (INPUT)
!         PT(KPROMA,KFLEV)      - FULL LEVEL TEMPERATURE         (INPUT)
!         PKAP(KPROMA,KFLEV)    - FULL LEVEL KAPPA (GPRCP)       (INPUT)

!         PTETA(KPROMA,KFLEV)   - POTENTIAL TEMPERATURE          (OUTPUT)

!        IMPLICIT ARGUMENTS : CONSTANTS FROM YOMCST.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        None.
!        Called by CPG.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-04
!        K. YESSAD (METEO-FRANCE CNRM/GMAP) 03/03/1992.
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RATM

      IMPLICIT LOGICAL (L)
!     INPUT:
      REAL PRESF(KPROMA,KFLEV)
      REAL PT(KPROMA,KFLEV)
      REAL PKAP(KPROMA,KFLEV)
!     OUTPUT
      REAL PTETA(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       1.    COMPUTES POTENTIAL TEMPERATURE.
!              -------------------------------

      ZUSRATM=1./RATM
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PTETA(JROF,JLEV)=
     &     +PT(JROF,JLEV)*(PRESF(JROF,JLEV)*ZUSRATM)**(-PKAP(JROF,JLEV))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPTET
