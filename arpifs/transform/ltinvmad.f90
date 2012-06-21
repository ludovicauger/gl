      SUBROUTINE LTINVMAD(CDCONF,PLPBUF,KLENB)


      USE YOMDIM   , ONLY : NDGL     ,NTMAX    ,NLEI1    ,NLEI2    ,
     &            NLEI3    ,NLEI4    ,NUMP
      USE YOMMUL   , ONLY : M
      USE YOMLAP   , ONLY : MYMS
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP

#ifdef DOC

!**** *LTINVMAD* - Multi tasking interface to LTINVAD.

!     Purpose.
!     --------
!        Multi tasking interface (also calls LTINVAD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *LTINVMAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  PLPBUF - IO-buffer for leg.pol.
!                              KLENB  - for IO scheme

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   LTINVAD - Perform inverse Legendre tranform step
!     ----------   INCINT - increment integer under lock

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-22
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 95-10-01 MPP Group - Support for Distributed Memory
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
!*    ZIA etc - workspace for transforms (see documentation)

      REAL ZIA(NLEI1,NLEI2)
      REAL ZLEPO(0:NLEI3,NLEI4),       ZEPSNM(0:NTMAX+2)
      REAL ZSOA1(0:NLEI3,NLEI2),       ZAOA1(0:NLEI3,NLEI2)
      REAL ZBUF(KLENB,NDGL)

      CHARACTER*1 CDCONF
!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

      DO
        ICOUNT = INCINT(M,1)
        IF (ICOUNT.GT.NUMP) EXIT
        IM = MYMS(ICOUNT)
        CALL LTINVAD(CDCONF,IM,ICOUNT,ZIA,ZLEPO,ZEPSNM,ZSOA1,ZAOA1,
     &               PLPBUF,KLENB,ZBUF)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTINVMAD

