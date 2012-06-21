      SUBROUTINE SUELLT

!**** *SUALLT * - Allocate additional space for trajectory.

!     Purpose.
!     --------
!           Allocate space for the spectral trajectory.
!                      for the mean of the wind in ALADIN
!**   Interface.
!     ----------
!        *CALL* *SUELLT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------
!        Common  YEMDIM
!        Pointer block  YEMSP
!        Pointer block  YEMSPT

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
!        Andras Horanyi CNRM/GMAP/EXT  (based on SUALLT)

!     Modifications.
!     --------------
!        Original : 95-07-19
!     Modified: 98-03-25 by C. Fischer and C. Soci - add test for allocations -


!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NTRALO   ,NSTART   ,NSTOP    ,NTSPL
      USE YOMCT1   , ONLY : NTRAJE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFLEVL
      USE YEMSP    , ONLY : SP5A1    ,SP5UB    ,SP5VB
      USE YOMNMIA  , ONLY : NITNMI
      USE YEMSPT   , ONLY : SPA1T

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

      IF (.NOT.ALLOCATED(SP5A1)) THEN
        ALLOCATE(SP5A1(NFLEVL,2))
      ENDIF
      WRITE(NULOUT,9990) 'SP5A1    ',SIZE(SP5A1    ),SHAPE(SP5A1    )
      SP5UB => SP5A1(1:NFLEVL,1)
      SP5VB => SP5A1(1:NFLEVL,2)
      IF(NTRAJE.EQ.0.OR.NTRAJE.EQ.1) THEN
        NTRALO=1
        IF (.NOT.ALLOCATED(SPA1T)) THEN
          ALLOCATE(SPA1T(NFLEVL,2,(NSTART-NITNMI):NSTOP,NTSPL))
        ENDIF
        WRITE(NULOUT,9990) 'SPA1T    ',SIZE(SPA1T    ),SHAPE(SPA1T    )
      ELSE
        WRITE(UNIT=NULOUT,FMT='('' NTRAJE IS NOT CORRECT FOR 
     &   ALADIN '')')
        CALL ABOR1('SUELLT')
      ENDIF
 
!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUELLT
