      SUBROUTINE DEALSC2


      USE YOMWM    , ONLY : FTHSOR
      USE YOMGT0B  , ONLY : GT0BUF
      USE YOMAUXB  , ONLY : GAUXBUF
      USE YOMGT9B  , ONLY : GT9BUF
      USE YOMGT5B  , ONLY : GT5BUF
      USE YOMGPPB  , ONLY : GPPBUF
      USE YOMGP5B  , ONLY : GP5BUF
      USE YOMGFUB  , ONLY : GFUBUF
      USE YOMXFUB  , ONLY : XFUBUF
      USE YOMGPUAB , ONLY : GPUABUF
      USE YOMVX    , ONLY : VMAX     ,VMOXM   ,VCFL
      USE YOMSPHB  , ONLY : SPHBUF
      USE YOMHOUB  , ONLY : HOUBUF
      USE YOMPINB  , ONLY : RPINBUF
      USE YOMLCZ   , ONLY : RLANBUF
      USE YOMMP    , ONLY : NSLSTA   ,NSLONL   ,NSLOFF   ,NSLEXT   ,
     &            NFPSTA   ,NFPONL   ,NFPOFF   ,NFPEXT
      USE YOMTPHY  , ONLY : TRAJPHYS ,TRAJPHSF
      USE YOMTRSL  , ONLY : TRAJSL
      USE YOMGTCB  , ONLY : GTCBUF
      USE YOMANEB  , ONLY : ANEBUF   ,NSTAANEB

#ifdef DOC

!**** *DEALSC2*   - Routine to release model gridpoint buffers and other
!                    arrays allocated in SUSC2

!     Purpose.
!     --------
!           To deallocate arrays
!**   Interface.
!     ----------
!        *CALL* *DEALSC2

!        Explicit arguments :
!        --------------------
!        None.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by FREEMEM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-09-28
!        Modified JUN 1997 by K. YESSAD: add missing deallocations.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)




!      ----------------------------------------------------------------

!*       3.    RELEASE ARRAYS ALLOCATED IN SUDYN
!              ---------------------------------

      IF (ALLOCATED(FTHSOR))     DEALLOCATE(FTHSOR)


!*       4.    RELEASE ARRAYS ALLOCATED IN SUSC2
!              ---------------------------------

      IF (ALLOCATED(GT0BUF))     DEALLOCATE(GT0BUF)
      IF (ALLOCATED(GAUXBUF))    DEALLOCATE(GAUXBUF)
      IF (ALLOCATED(GT9BUF))     DEALLOCATE(GT9BUF)
      IF (ALLOCATED(GT5BUF))     DEALLOCATE(GT5BUF)
      IF (ALLOCATED(GPPBUF))     DEALLOCATE(GPPBUF)
      IF (ALLOCATED(GP5BUF))     DEALLOCATE(GP5BUF)
      IF (ALLOCATED(GFUBUF))     DEALLOCATE(GFUBUF)
      IF (ALLOCATED(XFUBUF))     DEALLOCATE(XFUBUF)
      IF (ALLOCATED(GPUABUF))    DEALLOCATE(GPUABUF)

      IF (ALLOCATED(VMAX))       DEALLOCATE(VMAX)
      IF (ALLOCATED(VCFL))       DEALLOCATE(VCFL)
      IF (ALLOCATED(VMOXM))      DEALLOCATE(VMOXM)
      IF (ALLOCATED(SPHBUF))     DEALLOCATE(SPHBUF)
      IF (ALLOCATED(HOUBUF))     DEALLOCATE(HOUBUF)
      IF (ALLOCATED(RPINBUF))    DEALLOCATE(RPINBUF)

      IF (ALLOCATED(NSLSTA))     DEALLOCATE(NSLSTA)
      IF (ALLOCATED(NSLONL))     DEALLOCATE(NSLONL)
      IF (ALLOCATED(NSLOFF))     DEALLOCATE(NSLOFF)
      IF (ALLOCATED(NSLEXT))     DEALLOCATE(NSLEXT)
      IF (ALLOCATED(NFPSTA))     DEALLOCATE(NFPSTA)
      IF (ALLOCATED(NFPONL))     DEALLOCATE(NFPONL)
      IF (ALLOCATED(NFPOFF))     DEALLOCATE(NFPOFF)
      IF (ALLOCATED(NFPEXT))     DEALLOCATE(NFPEXT)
      IF (ALLOCATED(TRAJPHYS))   DEALLOCATE(TRAJPHYS)
      IF (ALLOCATED(TRAJPHSF))   DEALLOCATE(TRAJPHSF)
      IF (ALLOCATED(TRAJSL))     DEALLOCATE(TRAJSL)
      IF (ALLOCATED(GTCBUF))     DEALLOCATE(GTCBUF)
      IF (ALLOCATED(NSTAANEB))   DEALLOCATE(NSTAANEB)
      IF (ALLOCATED(ANEBUF))     DEALLOCATE(ANEBUF)


!*       4.    RELEASE ARRAYS ALLOCATED IN SULCZ
!              ---------------------------------

      IF (ALLOCATED(RLANBUF))    DEALLOCATE(RLANBUF)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE DEALSC2
