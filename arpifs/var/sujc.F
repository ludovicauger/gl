      SUBROUTINE SUJC

!**** *SUJC*   - Routine to initialize cost function common - YOMCOSJC
!*               weak constraint

!     Purpose.
!     --------
!           Initialize YOMCOSJC
!**   Interface.
!     ----------
!        *CALL* *SUJC

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCOSJC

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
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 91-02-15
!        L. Isaksen : 96-04-04  Adapted for Message Passing
!        E. Holm    : 97-12-15  Ozone included
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NF3D     ,NFD2D    ,NUMP
      USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,
     &            NGSTTPNT ,NGSQQPNT ,NGSO3PNT ,NGSPSPNT
      USE YOMCOSJC , ONLY : FJCCOST  ,RINCLJC

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------

!*       1.    RESET COST FUNCTION to 0.
!              -------------------------

      DO JMLOC=1,NUMP
        DO JVAR=1,NF3D+NFD2D
          FJCCOST(JVAR,JMLOC)=0.
        ENDDO
      ENDDO

!      -----------------------------------------------------------

!*       2.    CONTROL OF THE COST FUNCTION
!              ----------------------------

      DO JVAR=1,NF3D+NFD2D
        RINCLJC(JVAR)=0.
      ENDDO

!      -----------------------------------------------------------

!*       3.    Modify default settings for constraints.
!        ----------------------------------------------

!*    3.1   VORTICITY

      IF(NGMCOS(NGSJGPNT,NGSVRPNT).EQ.2) THEN
        RINCLJC(1)=1.
      ENDIF

!*    3.2   DIVERGENCE

      IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2) THEN
        RINCLJC(2)=1.
      ENDIF

!*    3.3   TEMPERATURE

      IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2) THEN
        RINCLJC(3)=1.
      ENDIF

!*    3.4   SPECIFIC HUMIDITY

      IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2) THEN
        RINCLJC(4)=0.
      ENDIF

!*    3.5   OZONE

      IF(NGMCOS(NGSJGPNT,NGSO3PNT).EQ.2) THEN
        RINCLJC(5)=0.
      ENDIF

!*    3.6   SURFACE PRESSURE

      IF(NGMCOS(NGSJGPNT,NGSPSPNT).EQ.2) THEN
        RINCLJC(NF3D+1)=1.
      ENDIF

!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE SUJC
