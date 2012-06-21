      SUBROUTINE SUELLT7

!**** *SUELLT7* - Allocate additional space for reference.

!     Purpose.
!     --------
!           Allocate space for the spectral reference.
!                      for the mean of the wind in ALADIN
!**   Interface.
!     ----------
!        *CALL* *SUELLT7*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------
!        Common  YEMDIM
!        Pointer block  YEMSP
!        Pointer block  YEMSPT7

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!      Description of the TL and AD for ALADIN

!     Author.
!     -------
!        Claude Fischer CNRM/GMAP/EXT  (based on SUELLT)

!     Modifications.
!     --------------
!        Original : 98-11-05


!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NTRALO   ,NSTART   ,NSTOP
      USE YOMCT1   , ONLY : NTRAJE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFLEVL
      USE YOMNMIA  , ONLY : NITNMI
      USE YEMSPT7  , ONLY : SPA1T7

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

      IF(NTRAJE.EQ.0.OR.NTRAJE.EQ.1) THEN
        NTRALO=1
        IF (.NOT.ALLOCATED(SPA1T7)) THEN
          ALLOCATE(SPA1T7(NFLEVL,2,(NSTART-NITNMI):NSTOP))
        ENDIF
        WRITE(NULOUT,9990) 'SPA1T7   ',SIZE(SPA1T7   ),SHAPE(SPA1T7   )
      ELSE
        WRITE(UNIT=NULOUT,FMT='('' NTRAJE IS NOT CORRECT FOR 
     &   ALADIN '')')
        CALL ABOR1('SUELLT7')
      ENDIF
 
!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUELLT7
