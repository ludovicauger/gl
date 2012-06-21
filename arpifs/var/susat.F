      SUBROUTINE SUSAT


!**** *SUSAT*   - INITIALIZE COMMON YOESAT

!     PURPOSE.
!     --------
!           INITIALIZE YOESAT, THE COMMON THAT CONTROLS THE
!           SIMULATION OF SATELLITE RADIANCES

!**   INTERFACE.
!     ----------
!        *CALL* *SUSAT

!        EXPLICIT ARGUMENTS :
!        --------------------
!            NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOESAT

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI
      USE YOESAT   , ONLY : NGEO     ,RGALT    ,RGNAD    ,RGNOR    ,
     &            RGSOU    ,RGWST    ,RGEAS    ,LGEOSE   ,LGEOSW   ,
     &            LGMS     ,LINDSA   ,LMTO

      IMPLICIT LOGICAL(L)

!*CALL COMDOC
!----------------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


      ISATEL=5
      DO JSATEL = 1 , ISATEL
        RGALT(JSATEL) = 0.
        RGNAD(JSATEL) = 0.
        RGNOR(JSATEL) = 0.
        RGSOU(JSATEL) = 0.
        RGWST(JSATEL) = 0.
        RGEAS(JSATEL) = 0.
      ENDDO

      IF (NGEO.NE.0) THEN

!      ----------------------------------------------------------------

!*       2.    MODIFY DEFAULT VALUES FOR THE VARIOUS GEO.SATELLITES
!              ----------------------------------------------------


        ISATEL = 0
        ZDEGRAD = RPI / 180.

        WRITE(UNIT=NULOUT,FMT='('' COMMON YOESAT '')')
        WRITE(UNIT=NULOUT,FMT='('' NGEO  = '',I1 )') NGEO
!      ----------------------------------------------------------------

!*       2.1   GOES EAST SATELLITE
!              -------------------


        IF (LGEOSE) THEN
          ISATEL = ISATEL + 1
          RGALT(ISATEL) = 0.
          RGALT(ISATEL) = 35793000.
          RGNAD(ISATEL) = 285. * ZDEGRAD
          RGNOR(ISATEL) = +70. * ZDEGRAD
          RGSOU(ISATEL) = -70. * ZDEGRAD
          RGWST(ISATEL) = RGNAD(ISATEL) -70. * ZDEGRAD
          RGEAS(ISATEL) = RGNAD(ISATEL) +70. * ZDEGRAD
          WRITE(UNIT=NULOUT,FMT='('' LGOESE = '',L5
     &     ,'' ALTITUDE  ='',F10.0
     &     ,'' LONG.NADIR='',F9.6
     &     ,'' LIMFOV N. ='',F9.6
     &     ,'' S. ='',F9.6
     &     ,'' W. ='',F9.6
     &     ,'' E. ='',F9.6
     &     )')
     &     LGEOSE,RGALT(ISATEL),RGNAD(ISATEL)
     &     ,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
        ENDIF

!      ----------------------------------------------------------------

!*       2.2   GOES WEST SATELLITE
!              -------------------


        IF (LGEOSW) THEN
          ISATEL = ISATEL + 1
          RGALT(ISATEL) = 0.
          RGALT(ISATEL) = 35793000.
          RGNAD(ISATEL) = 225. * ZDEGRAD
          RGNOR(ISATEL) = +70. * ZDEGRAD
          RGSOU(ISATEL) = -70. * ZDEGRAD
          RGWST(ISATEL) = RGNAD(ISATEL) -70. * ZDEGRAD
          RGEAS(ISATEL) = RGNAD(ISATEL) +70. * ZDEGRAD
          WRITE(UNIT=NULOUT,FMT='('' LGEOSW = '',L5
     &     ,'' ALTITUDE  ='',F10.0
     &     ,'' LONG.NADIR='',F9.6
     &     ,'' LIMFOV N. ='',F9.6
     &     ,'' S. ='',F9.6
     &     ,'' W. ='',F9.6
     &     ,'' E. ='',F9.6
     &     )')
     &     LGEOSW,RGALT(ISATEL),RGNAD(ISATEL)
     &     ,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
        ENDIF

!      ----------------------------------------------------------------

!*       2.3   G.M.S. SATELLITE
!              ----------------


        IF (LGMS) THEN
          ISATEL = ISATEL + 1
          RGALT(ISATEL) = 0.
          RGALT(ISATEL) = 35793000.
          RGNAD(ISATEL) = 140. * ZDEGRAD
          RGNOR(ISATEL) = +70. * ZDEGRAD
          RGSOU(ISATEL) = -70. * ZDEGRAD
          RGWST(ISATEL) = RGNAD(ISATEL) -70. * ZDEGRAD
          RGEAS(ISATEL) = RGNAD(ISATEL) +70. * ZDEGRAD
          WRITE(UNIT=NULOUT,FMT='('' LGMS   = '',L5
     &     ,'' ALTITUDE  ='',F10.0
     &     ,'' LONG.NADIR='',F9.6
     &     ,'' LIMFOV N. ='',F9.6
     &     ,'' S. ='',F9.6
     &     ,'' W. ='',F9.6
     &     ,'' E. ='',F9.6
     &     )')
     &     LGMS,RGALT(ISATEL),RGNAD(ISATEL)
     &     ,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
        ENDIF

!      ----------------------------------------------------------------

!*       2.4   INDSAT SATELLITE
!              ----------------


        IF (LINDSA) THEN
          ISATEL = ISATEL + 1
          RGALT(ISATEL) = 0.
          RGALT(ISATEL) = 35793000.
! ????      RGNAD(ISATEL) = 70. * ZDEGRAD
          RGNAD(ISATEL) = 0.
          RGNOR(ISATEL) = +70. * ZDEGRAD
          RGSOU(ISATEL) = -70. * ZDEGRAD
          RGWST(ISATEL) = 0.
          RGEAS(ISATEL) = 0.
          WRITE(UNIT=NULOUT,FMT='('' LINDSA = '',L5
     &     ,'' ALTITUDE  ='',F10.0
     &     ,'' LONG.NADIR='',F9.6
     &     ,'' LIMFOV N. ='',F9.6
     &     ,'' S. ='',F9.6
     &     ,'' W. ='',F9.6
     &     ,'' E. ='',F9.6
     &     )')
     &     LINDSA,RGALT(ISATEL),RGNAD(ISATEL)
     &     ,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
        ENDIF

!      ----------------------------------------------------------------

!*       2.5   METEOSAT SATELLITE
!              ------------------


        IF (LMTO) THEN
          ISATEL = ISATEL + 1
          RGALT(ISATEL) = 35793000.
          RGNAD(ISATEL) = 0. * ZDEGRAD
          RGNOR(ISATEL) = +70. * ZDEGRAD
          RGSOU(ISATEL) = -70. * ZDEGRAD
          RGWST(ISATEL) = 2. * RPI - 70. * ZDEGRAD
          RGEAS(ISATEL) = +70. * ZDEGRAD
          WRITE(UNIT=NULOUT,FMT='('' LMTO   = '',L5
     &     ,'' ALTITUDE  ='',F10.0
     &     ,'' LONG.NADIR='',F9.6
     &     ,'' LIMFOV N. ='',F9.6
     &     ,'' S. ='',F9.6
     &     ,'' W. ='',F9.6
     &     ,'' E. ='',F9.6
     &     )')
     &     LMTO,RGALT(ISATEL),RGNAD(ISATEL)
     &     ,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
        ENDIF

      ENDIF

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSAT
