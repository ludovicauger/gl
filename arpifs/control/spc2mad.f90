      SUBROUTINE SPC2MAD(CDCONF)


      USE YOMDIM   , ONLY : NUMP
      USE YOMMUL   , ONLY : M
      USE YOMLAP   , ONLY : MYMS

#ifdef DOC

!**** *SPC2MAD* - Multi tasking interface to SPC2AD

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC2AD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPC2MAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!                            NONE.
!     Method.
!     -------

!     Externals.   SPC2AD - Adjoint of spectral space computations - 2-D case
!     ----------   INCINT - increment integer under lock
!                  Called by SPCHAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (MAR 1994): multitasking on zonal wave number.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF
!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

 100  CONTINUE
      ICOUNT=INCINT(M,1)
      IF(ICOUNT.LE.NUMP) THEN
        IM=MYMS(ICOUNT)
        CALL SPC2AD(CDCONF,IM)
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPC2MAD
