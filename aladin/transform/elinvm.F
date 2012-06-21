      SUBROUTINE ELINVM(CDCONF,PLPBUF,KLENB,KWORK)

!**** *ELINVM* - Multi-tasking interface to ELINV.

!     Purpose.
!     --------
!        Multi tasking interface (also calls ELINV single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *ELINVM(CDCONF,PLPBUF,KLENB,KWORK)

!        Explicit arguments :
!        --------------------  KWORK : size of the work  array for FFT
!                              CDCONF: configuration
!                              PLPBUF: IO buffer for the FFT
!                              KLENB : length of IO buffer

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ELINV - Inverse Fourier Tranform
!     ----------  INCINT - increment integer under lock

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-07
!        Checked  : 95-06-06  F90-LD
!        Modified : 95-07-25  A. Horanyi, argument change in ELINV
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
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
        CALL ELINV(CDCONF,KWORK,IM,ICOUNT,PLPBUF,KLENB,ZBUF)
        IF (LMLTTH) THEN
          CALL BUFUSER(73,IM)
        ENDIF
        GO TO 100
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELINVM

