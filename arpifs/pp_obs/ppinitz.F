      SUBROUTINE PPINITZ(KPROMA,KSTART,KPROF,KFLEV,
     &                   PRGEOPH,PRGEOPF,
     &                   PRXP,PRXPD)

!**** *PPINITZ* - SET UP HELP-ARRAYS FOR VERTICAL (Z) INTERPOLATION

!     PURPOSE.
!     --------

!        SETS UP HELP-ARRAYS FOR Z LEVEL VERTICAL INTERPOLATION.
!     MUST BE CALLED BEFORE ANY INTEERPOLATION ROUTINES.

!**   INTERFACE.
!     ----------

!        *CALL* *PPINITZ(KPROMA,KSTART,KPROF,KFLEV,
!                        PRGEOPH,PRGEOPF,
!                        PRXP,PRXPD)

!        EXPLICIT ARGUMENTS :
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSIONS
!        KSTART                    - START OF WORK
!        KPROF                     - DEPTH OF WORK
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS
!        PRGEOPH(KPROMA,0:KFLEV)   - INPUT HALF LEVEL PRESSURES
!        PRGEOPF(KPROMA,KFLEV)     - INPUT FULL LEVEL PRESSURES

!        PRXP(KPROMA,0:KFLEV,NPPM )- HALF,FULL AND LN HALF,FULL LEVEL
!                                    GEOPOTENTIALAS
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(Z) AND 1./D(LN(Z))


!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC *ECMWF*

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM

      IMPLICIT LOGICAL(L)

      REAL
     & PRGEOPH(KPROMA,0:KFLEV     )
     & ,PRGEOPF(KPROMA,  KFLEV     )
     & ,PRXP   (KPROMA,0:KFLEV,NPPM)
     & ,PRXPD  (KPROMA,0:KFLEV,NPPM)

!     ------------------------------------------------------------------

!*       1.    COMPUTE HELP VARIABLES RELATED TO INPUT GRID.
!              ---------------------------------------------


!*       1.1   GEOP./LN GEOP.  AT HALF AND FULL LEVELS

      DO JFLEV=1,KFLEV
        DO JL=KSTART,KPROF
          PRXP(JL,JFLEV,1)=PRGEOPH(JL,JFLEV)
          PRXP(JL,JFLEV,2)=PRGEOPF(JL,JFLEV)
!     PRXP(JL,JFLEV,3)=ALOG(PRGEOPH(JL,JFLEV))
!     PRXP(JL,JFLEV,4)=ALOG(PRGEOPF(JL,JFLEV))
          PRXP(JL,JFLEV,3)=     PRGEOPH(JL,JFLEV)
          PRXP(JL,JFLEV,4)=     PRGEOPF(JL,JFLEV)
        ENDDO
      ENDDO

      DO JL=KSTART,KPROF
        PRXP(JL,0,1)=PRGEOPH(JL,0)
        PRXP(JL,0,2)=1000000.
!     PRXP(JL,0,3)=ALOG(1000000.)
!     PRXP(JL,0,4)=ALOG(1000000.)
        PRXP(JL,0,3)=PRGEOPH(JL,0)
        PRXP(JL,0,4)=1000000.
      ENDDO

!*       1.2   1/D(Z) AND 1/D(LN(Z))

      DO JSLCT=1,NPPM
        DO JFLEV=0,KFLEV-1
          DO JL=KSTART,KPROF
            PRXPD(JL,JFLEV,JSLCT)=1.0/
     &       (PRXP(JL,JFLEV,JSLCT)-PRXP(JL,JFLEV+1,JSLCT))
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPINITZ

