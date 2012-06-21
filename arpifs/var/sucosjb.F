      SUBROUTINE SUCOSJB

!**** *SUCOSJB*- Routine to initialize cost function common - YOMCOSJB
!*               First Guess constraint

!     Purpose.
!     --------
!           Initialize YOMCOSJB
!**   Interface.
!     ----------
!        *CALL* *SUCOSJB

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCOSJB

!     Method.
!     -------
!        See documentation
!        RINCLJB(JVAR)  is used to control the contributions to 
!                       FJBCOST(JVAR,1:NUMP)

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley   *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-16
!        L.Isaksen: 94-04-04  Simplified, and adapted for Message Passing
!        E.Holm   : 97-12-15  Ozone included
!        E.Andersson98-07-11  TOVS control variable
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NF3D     ,NFD2D
      USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,
     &            NGSTTPNT ,NGSQQPNT ,NGSO3PNT ,NGSPSPNT
      USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
      USE YOMCVA   , ONLY : NVATOVV
      USE YOMVAR   , ONLY : LTOVSCV

      IMPLICIT NONE
      INTEGER J
!      -----------------------------------------------------------

!*       1.    RESET COST FUNCTION to 0.
!              -------------------------

      FJBCOST(:,:)=0.

!      -----------------------------------------------------------

!*       2.    EXCLUDE ALL FIELDS FROM THE MINIMIZATION
!              ----------------------------------------

!     2.2 SPECTRAL SPACE

      RINCLJB(:)=0.

!      -----------------------------------------------------------

!*       4.    Modify default settings for constraints in spectral space
!              ---------------------------------------------------------

!     4.1   VORTICITY
      IF(NGMCOS(NGSJGPNT,NGSVRPNT).EQ.2) THEN
        RINCLJB(1)=1.
      ENDIF

!     4.2   DIVERGENCE
      IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2) THEN
        RINCLJB(2)=1.
      ENDIF

!     4.3   TEMPERATURE
      IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2) THEN
        RINCLJB(3)=1.
      ENDIF

!     4.4   SPECIFIC HUMIDITY
      IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2) THEN
        RINCLJB(4)=1.
      ENDIF

!     4.5   OZONE
      IF(NGMCOS(NGSJGPNT,NGSO3PNT).EQ.2) THEN
        RINCLJB(5)=1.
      ENDIF

!     4.6   SURFACE PRESSURE
      IF(NGMCOS(NGSJGPNT,NGSPSPNT).EQ.2) THEN
        RINCLJB(NF3D+1)=1.
      ENDIF

!     4.7   TOVS CONTROL VARIABLE
      IF(LTOVSCV) THEN
        DO J=1,NVATOVV
          RINCLJB(NF3D+NFD2D+J)=1.
        ENDDO
      ENDIF

!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE SUCOSJB
