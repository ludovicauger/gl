      SUBROUTINE LTDIRMAD(CDCONF,PLPBUF,KLENB)


      USE YOMDIM   , ONLY : NDGL     ,NTMAX    ,NLED1    ,NLED2    ,
     &            NLED3    ,NLED4    ,NLED5    ,NUMP
      USE YOMMUL   , ONLY : M
      USE YOMLAP   , ONLY : MYMS
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP

#ifdef DOC

!**** *LTDIRMAD* - Multi tasking interface to LTDIRAD

!     Purpose.
!     --------
!        Multi tasking interface (also calls LTDIRAD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *LTDIRMAD(CDCONF,PLPBUF,KELNB)*

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  PLPBUF,KLENB - for IO scheme

!        Implicit arguments : None.
!        --------------------

!     Method.
!     -------

!     Externals.   LTDIRAD - Direct Legendre tranform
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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PLPBUF(NBLIOLP,NIOBFLP)

!*    ZSIA etc. - work space for tranforms (see documentation)

      REAL ZSIA(0:NLED1,NLED2),       ZAIA(0:NLED1,NLED2)
      REAL ZLEPO(NLED3,0:NLED1),      ZEPSNM(0:NTMAX+2)
      REAL ZOA1(NLED4,NLED2),         ZOA2(NLED4,NLED5)
      REAL ZBUF(KLENB,NDGL)
      CHARACTER*1 CDCONF
!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

 100  CONTINUE
      ICOUNT=INCINT(M,1)
      IF(ICOUNT.LE.NUMP) THEN
        IM=MYMS(ICOUNT)
        CALL LTDIRAD(CDCONF,IM,ICOUNT,ZSIA,ZAIA,ZLEPO,ZEPSNM,ZOA1,
     &              ZOA2,PLPBUF,KLENB,ZBUF)
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LTDIRMAD
