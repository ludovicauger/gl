      SUBROUTINE SUELLR

!**** *SUALLT * - Allocate additional space for first guess.

!     Purpose.
!     --------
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
!        Liviu DRAGULANESCU  (based on suallr of Arpege)

!     Modifications.
!     --------------
!        Original : 97-04-29


!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFLEV
      USE YEMSP    , ONLY : SP7A1    ,SP7UB    ,SP7VB

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

      ICONF=NCONF/100
      IF(ICONF.EQ.1.OR.ICONF.EQ.8.OR.ICONF.EQ.6) THEN
        ALLOCATE(SP7A1(NFLEV,2))
        WRITE(NULOUT,9990) 'SP7A1    ',SIZE(SP7A1    ),SHAPE(SP7A1    )
        SP7UB => SP7A1(1:NFLEV,1)
        SP7VB => SP7A1(1:NFLEV,2)
      ENDIF
 
!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUELLR
