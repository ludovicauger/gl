      SUBROUTINE SUALLPT



      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : NPRINTLEV,LMESSP   ,LALLOPR
      USE YOMGTNB  , ONLY : NLENGTNB ,GTNBUF
      USE YOMLUN   , ONLY : NULOUT
      USE YOMTEND  , ONLY : GTENDU   ,GTENDV   ,GTENDT   ,GTNDPS
      USE YOMGEM   , ONLY : NGPTOT


#ifdef DOC

!**** *SUALLPT * - Allocate additional space for physical tendencies.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUALLPT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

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
!        Bill Heckley  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-05-22
!        L. Isaksen : 97-09-09  Message passing arrays allocated here
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------


      WRITE(UNIT=NULOUT,FMT='(
     &      ''  ALLOCATE SPACE FOR THE GRID-POINT FIELDS '',
     &      '' CONTAINING THE DIABATIC PHYSICAL TENDENCIES '')')

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      IF (LMESSP) THEN
        ALLOCATE(GTENDU(NGPTOT,NFLEVG))
        IF(LLP)WRITE(IU,9990) 'GTENDU   ',SIZE(GTENDU   ),SHAPE(GTENDU)
        ALLOCATE(GTENDV(NGPTOT,NFLEVG))
        IF(LLP)WRITE(IU,9990) 'GTENDV   ',SIZE(GTENDV   ),SHAPE(GTENDV)
        ALLOCATE(GTENDT(NGPTOT,NFLEVG))
        IF(LLP)WRITE(IU,9990) 'GTENDT   ',SIZE(GTENDT   ),SHAPE(GTENDT)
        ALLOCATE(GTNDPS(NGPTOT))
        IF(LLP)WRITE(IU,9990) 'GTNDPS   ',SIZE(GTNDPS   ),SHAPE(GTNDPS)
      ELSE
        ALLOCATE(GTNBUF(NLENGTNB))
        IF(LLP)WRITE(IU,9990) 'GTNBUF   ',SIZE(GTNBUF   ),SHAPE(GTNBUF)
      ENDIF

!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUALLPT
