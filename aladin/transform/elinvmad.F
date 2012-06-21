      SUBROUTINE ELINVMAD(CDCONF,PLPBUF,KLENB,KWORK)

!**** *ELINVMAD* - Multi-tasking interface to ELINVAD - adjoint

!     Purpose.
!     --------
!        Multi tasking interface (also calls ELINVAD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *ELINVMAD(CDCONF,PLPBUF,KLENB,KWORK)

!        Explicit arguments :   
!        --------------------  CDCONF: configuration                             
!                              PLPBUF: IO buffer for the FFT
!                              KLENB : length of IO buffer
!                              KWORK : size of the work  array for FFT99

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ELINVAD - Inverse Fourier Tranform - adjoint
!     ----------  INCINT - increment integer under lock

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms 
!                            according to ARPEGE (based on ELINVM)

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NUMP
      USE YOMMUL   , ONLY : M
      USE YOMCT0   , ONLY : LMLTTH
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMLAP   , ONLY : MYMS

      IMPLICIT LOGICAL (L)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL ZBUF(KLENB,NDGLG)
      CHARACTER*1 CDCONF

!     ------------------------------------------------------------------

!*       1.    LOOP OVER PACKS OF MERIDIONAL WAVENUMBER
!              -----------------------------------------

 100  CONTINUE
      ICOUNT=INCINT(M,1)
      IF(ICOUNT.LE.NUMP) THEN
        IM=MYMS(ICOUNT)
        IF (LMLTTH) THEN
          CALL BUFUSER(72,IM)
        ENDIF
        CALL ELINVAD(CDCONF,KWORK,IM,ICOUNT,PLPBUF,KLENB,ZBUF)
        IF (LMLTTH) THEN
          CALL BUFUSER(73,IM)
        ENDIF
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELINVMAD
