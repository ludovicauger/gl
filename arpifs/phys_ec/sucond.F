#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE SUCOND ( KULOUT , KLEV , PETA )

!**** *SUCOND* - INITIALIZE COMMON YOECND CONTROLLING LARGE-SCALE COND.

!     PURPOSE.
!     --------
!           INITIALIZE YOECND, THE COMMON THAT CONTROLS THE
!           LARGE-SCALE CONDENSATION ROUTINE OF THE MODEL.

!**   INTERFACE.
!     ----------
!        CALL *SUCOND* FROM *SUPHEC*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECND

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

      USE YOMCST   , ONLY : RG
      USE YOEPHY   , ONLY : LEEVAP
      USE YOECND   , ONLY : CEVAPCU  ,REPFLM   ,REPFLS   ,REPQMI

      IMPLICIT LOGICAL(L)

!      ----------------------------------------------------------------

!*       0.    ARRAY DIMENSIONS
!              ----------------

      REAL PETA(KLEV)

!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


      DO JK=1,KLEV
        IF(LEEVAP) THEN
          CEVAPCU(JK)=1.93E-6*261.*SQRT(1.E3/(38.3*0.293)
     &     *SQRT(PETA(JK))) * 0.5/RG
        ELSE
          CEVAPCU(JK)=0.0
        ENDIF   
      ENDDO

      REPFLM=1.E-24
      REPFLS=SQRT(REPFLM)

      REPQMI=1.E-12

!     -----------------------------------------------------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOECND '')')

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUCOND
