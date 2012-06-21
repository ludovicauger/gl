      SUBROUTINE CNT3TL

!**** *CNT3TL*  - LEVEL 3 CONTROL ROUTINE OF THE MODEL

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CNT3TL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-09-25 p.c and JN.T - remove useless logic
!        Modified : 93-04-13 L. Labbe - Initialize grid point orography
!        Modified : 94-03-09 L. Labbe - Use of NMI after the run (821)
!        Modified : 94-08-05 J.N. Thepaut - Filter for the variational jobs.
!     ----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMSENS  , ONLY : NGNMI    ,LOROCTV
      USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,LNMIRQ   ,LNPROJ
      USE YOMMP    , ONLY : NUMVMO

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS.
!              ---------------------------

      WRITE(UNIT=NULOUT,FMT='('' START CNT3TL'')')
      CALL SU3YOM
!      -----------------------------------------------------------

!*       2.    RESTART OPTION NOT SUPPORTED.
!              -----------------------------

!      -----------------------------------------------------------

!*       3.    START.
!              ------

      CALL CSTA

!*       3.1   INITIALIZATION OF OROGRAPHY AS CONTROL VARIABLE
!              -----------------------------------------------

      IF(LOROCTV)THEN
        CALL SUORCTV
      ENDIF
!      -----------------------------------------------------------

!*       4.    FILTERING. 
!              ----------


!*       4.1   NORMAL MODE INITIALIZATION.
!              ---------------------------

      IF (NGNMI.EQ.0)THEN
        IF (LNMIRQ) THEN
          CALL CNMITL
        ELSEIF (LNPROJ) THEN
          CALL FLTMODE(NVMOD,NVMODPP,NUMVMO)
        ENDIF
      ENDIF

!      -----------------------------------------------------------

!*       5.    INTEGRATION.
!              ------------

      CALL CNT4TL
!      -----------------------------------------------------------

!*       6.    NORMAL MODE INITIALIZATION.
!              ---------------------------

      IF (LNMIRQ.AND.NGNMI.EQ.1) THEN
        CALL CNMITL
      ENDIF
      WRITE(UNIT=NULOUT,FMT='('' END CNT3TL'')')
      RETURN
      END SUBROUTINE CNT3TL
