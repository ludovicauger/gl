      SUBROUTINE GPTFP(KSTART,KPROF,PGP9,PGP0,PGP1)

!**** *GPTFP* - Timefilter for surface fields

!     Purpose.
!     --------
!           Performs the time-filtering for physics fields

!**   Interface.
!     ----------
!        *CALL* *GPTFP(...)

!        Explicit arguments :
!        --------------------
!                              KSTART -  start of work
!                              KPROF  -  depth of work
!                              PGP9 - timestep t-dt
!                              PGP0 - timestep t
!                              PGP1 - timestep t+dt

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 95-01-18
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPROMA
      USE YOMDPHY  , ONLY : NGPP
      USE YOMDYN   , ONLY : REPSP1

      IMPLICIT LOGICAL(L)

      REAL PGP0(NPROMA,NGPP),PGP9(NPROMA,NGPP),PGP1(NPROMA,NGPP)
!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER
!           -------------------

      ZZPHY=1.-REPSP1
      DO JFLD=1,NGPP
        DO JROF=KSTART,KPROF
          PGP9(JROF,JFLD) = REPSP1*PGP1(JROF,JFLD)+ZZPHY*PGP0(JROF,JFLD)
          PGP0(JROF,JFLD) = PGP1(JROF,JFLD)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPTFP
