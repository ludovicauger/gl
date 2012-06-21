      SUBROUTINE ESPNORMBL(PX,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR)

      USE YOMDIM   , ONLY : NSPEC2
      USE YEMDIM   , ONLY : NSECPL

#ifdef DOC

!**** *ESPNORMBL* - Compute norms in spectral space, interface

!     Purpose.
!     --------
!        Compute the norm in spectral space

!**   Interface.
!     ----------
!        *CALL* *ESPNORMBL(PX,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        KLEV              : level of computation                (input)
!        PS(NFLEV)         : norm of the field                   (output)
!        PAVE              : Average over the levels             (output)
!        PMET(NSECPL)      : Metric                              (input)
!        KFLEV, KFLSUR     : first dimensioning of output and    (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls ESPNORMB.
!      Called by ESPNORMSM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!                   97-02-15 G. Radnoti simplified norms for ALADIN
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PX(KFLSUR,NSPEC2)
      REAL PS(KFLEV)
      REAL PMET(NSECPL)
      CHARACTER*8 CLINFO

!     ------------------------------------------------------------------

!*       1.    Call ESPNORMB.
!              --------------

      CALL ESPNORMB(PX,KLEV,PS,PMET,KFLEV,KFLSUR)

!     ------------------------------------------------------------------

!*       2.    Computes final norms and vertical average.
!              ------------------------------------------

      PAVE=0 
      DO JLEV=1,KLEV
        PS(JLEV)=SQRT(PS(JLEV))
        PAVE=PAVE+PS(JLEV)
      ENDDO
      PAVE=PAVE/REAL(KLEV)


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPNORMBL
