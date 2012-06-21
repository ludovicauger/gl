      SUBROUTINE PPINITZTL (KPROMA,KSTART,KPROF,KFLEV,
     &                      PRGEOPH,PRGEOPF,
     &                      PRXP,PRXPD,
     &                      PRGEOPH5,PRGEOPF5,PRXP5)

!**** *PPINITZ* - SET UP HELP-ARRAYS FOR VERTICAL (Z) INTERPOLATION
!                 TANGENT LINEAR VERSION

!     PURPOSE.
!     --------

!        SETS UP HELP-ARRAYS FOR Z LEVEL VERTICAL INTERPOLATION.
!     MUST BE CALLED BEFORE ANY INTEERPOLATION ROUTINES.

!**   INTERFACE.
!     ----------

!     SUBROUTINE PPINITZTL (KPROMA,KSTART,KPROF,KFLEV,
!    I                      PRGEOPH,PRGEOPF,
!    O                      PRXP,PRXPD,
!    R                      PRGEOPH5,PRGEOPF5,PRXP5)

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
!        PRGEOPH5(KPROMA,0:KFLEV)   - INPUT HALF LEVEL PRESSURES
!        PRGEOPF5(KPROMA,KFLEV)     - INPUT FULL LEVEL PRESSURES

!        PRXP5(KPROMA,0:KFLEV,NPPM )- HALF,FULL AND LN HALF,FULL LEVEL
!                                    GEOPOTENTIALAS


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
!        (TANGENT LINEAR VERSION - MIKE FISHER *ECMWF*)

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

      REAL
     & PRGEOPH5(KPROMA,0:KFLEV     )
     & ,PRGEOPF5(KPROMA,  KFLEV     )
     & ,PRXP5   (KPROMA,0:KFLEV,NPPM)
!     ------------------------------------------------------------------

!*       1.    COMPUTE HELP VARIABLES RELATED TO INPUT GRID.
!              ---------------------------------------------


!*       1.1   GEOP./LN GEOP.  AT HALF AND FULL LEVELS

      DO JFLEV=1,KFLEV
        DO JL=KSTART,KPROF
          PRXP(JL,JFLEV,1)=PRGEOPH(JL,JFLEV)
          PRXP(JL,JFLEV,2)=PRGEOPF(JL,JFLEV)
          PRXP(JL,JFLEV,3)=     PRGEOPH(JL,JFLEV)
          PRXP(JL,JFLEV,4)=     PRGEOPF(JL,JFLEV)
        ENDDO
      ENDDO

      DO JL=KSTART,KPROF
        PRXP(JL,0,1)=PRGEOPH(JL,0)
        PRXP(JL,0,2)=0.
        PRXP(JL,0,3)=PRGEOPH(JL,0)
        PRXP(JL,0,4)=0.
      ENDDO

!*       1.2   1/D(Z) AND 1/D(LN(Z))

      DO JSLCT=1,NPPM
        DO JFLEV=0,KFLEV-1
          DO JL=KSTART,KPROF
            ZTEMP = 1.0/(PRXP5(JL,JFLEV,JSLCT)-PRXP5(JL,JFLEV+1,JSLCT))
            PRXPD(JL,JFLEV,JSLCT)= ZTEMP*ZTEMP*
     &       (PRXP(JL,JFLEV+1,JSLCT)-PRXP(JL,JFLEV,JSLCT))
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPINITZTL

