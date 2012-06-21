      SUBROUTINE SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

      USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NUMP
      USE YOMMUL   , ONLY : M

#ifdef DOC

!**** *SPNORMBM* - Compute norms in spectral space, multitasking interface

!     Purpose.
!     --------
!        Compute the norm in spectral space for a given level and
!        a given n (and m)

!**   Interface.
!     ----------
!        *CALL* *SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        PSN(KFLEV,NUMP)   : spectrum at constant n             (output)
!        PSM(KFLEV,NUMP)   : spectrum at constant m             (output)
!        KLEV              : level of computation                (input)
!        PMET(0:NSMAX)     : metric                              (input)
!        KFLEV, KFLSUR     : First dimension of output and       (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls SPNORMB.
!      Called by SPNORMBE and SPNORMBL.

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PX(KFLSUR,NSPEC2)
      REAL PSN(KFLEV,NUMP)
      REAL PSM(KFLEV,NUMP)
      REAL PMET(0:NSMAX)

!     ------------------------------------------------------------------

!*       1.    CALL SPNORMB.
!              -------------

      IMAX=KLEV*NUMP

      DO
        IL=INCINT(M,1)
        IF (IL.GT.IMAX) EXIT
        ILEVLOC=1+(IL-1)/NUMP
        INMLOC=MOD(IL-1,NUMP)+1
        CALL SPNORMB(PX,ILEVLOC,INMLOC,PSN,PSM,PMET,KFLEV,KFLSUR)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPNORMBM
