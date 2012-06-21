      SUBROUTINE GPTFPAD(KSTART,KPROF,PGP9,PGP0,PGP1)

!**** *GPTFPAD* - Adjoint timefilter for surface fields

!     Purpose.
!     --------
!           Performs the time-filtering for physics fields

!**   Interface.
!     ----------
!        *CALL* *GPTFPAD(...)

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
!        J.F. Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!      Original : 96-01-08 (from GPTFP)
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
          PGP1(JROF,JFLD) = PGP1(JROF,JFLD)+PGP0(JROF,JFLD)
          PGP0(JROF,JFLD) = 0.
          PGP1(JROF,JFLD) = PGP1(JROF,JFLD)+REPSP1*PGP9(JROF,JFLD)
          PGP0(JROF,JFLD) = PGP0(JROF,JFLD)+ ZZPHY*PGP9(JROF,JFLD)
          PGP9(JROF,JFLD) = 0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPTFPAD
