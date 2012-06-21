      SUBROUTINE SPC2M(CDCONF)


      USE YOMDIM   , ONLY : NUMP
      USE YOMMUL   , ONLY : M
      USE YOMLAP   , ONLY : MYMS

#ifdef DOC

!**** *SPC2M* - Multi tasking interface to SPC2

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC2 single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPC2M(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!                            NONE.
!     Method.
!     -------

!     Externals.   SPC2 - Spectral space computations - 2-D case
!     ----------   INCINT - increment integer under lock
!                  Called by SPCH.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (JAN 1994): multitasking on zonal wave number.
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF
!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

      DO
        ICOUNT=INCINT(M,1)
        IF(ICOUNT.GT.NUMP) EXIT
        IM=MYMS(ICOUNT)
        CALL SPC2(CDCONF,IM)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPC2M
