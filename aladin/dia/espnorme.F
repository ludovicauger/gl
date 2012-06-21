      SUBROUTINE ESPNORME(PX,PY,PU,PV,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR)

      USE YOMDIM   , ONLY : NSPEC2
      USE YEMDIM   , ONLY : NSECPL

#ifdef DOC

!**** *ESPNORME* - Compute norms in spectral space

!     Purpose.
!     --------
!        Compute the norm in spectral space, used for KE

!**   Interface.
!     ----------
!        *CALL* *ESPNORME(PX,PY,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        PY(KFLSUR,NSPEC2) : Input array                         (input)
!        PU(KFLSUR)        : Input array of mean wind u          (input)
!        PV(KFLSUR)        : Input array of mean wind v          (input)
!        KLEV              : level of computation                (input)
!        PS(KFLEV)         : norm of the field                   (output)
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
!                   97-02-15 G. Radnoti  simplified norms for ALADIN 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PX(KFLSUR,NSPEC2)
      REAL PY(KFLSUR,NSPEC2)
      REAL PU(KFLSUR),PV(KFLSUR)
      REAL PS(KFLEV)
      REAL ZS(KFLEV)
      REAL PMET(NSECPL)
      CHARACTER*8 CLINFO

!     ------------------------------------------------------------------

!*       1.    Call ESPNORMB.
!              --------------


      CALL ESPNORMB(PX,KLEV,PS,PMET,KFLEV,KFLSUR)

      CALL ESPNORMB(PY,KLEV,ZS,PMET,KFLEV,KFLSUR)

      DO JLEV=1,KLEV
        PS(JLEV)=(PU(JLEV)*PU(JLEV)+PV(JLEV)*PV(JLEV)+
     &   PS(JLEV)+ZS(JLEV))*.5
      ENDDO

!     ------------------------------------------------------------------

!*       2.    Computes vertical average
!              --------------------------


      PAVE=0.
      DO JLEV=1,KLEV
        PAVE=PAVE+PS(JLEV)
      ENDDO
      PAVE=PAVE/REAL(KLEV)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPNORME
