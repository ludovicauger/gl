      SUBROUTINE SUCLD ( KLEV , PETA )


!**** *SUCLD*   - INITIALIZE COMMON YOECLD CONTROLLING *CLOUD*

!     PURPOSE.
!     --------
!           INITIALIZE YOECLD

!**   INTERFACE.
!     ----------
!        CALL *SUCLD* FROM *SUPHEC*
!              -----        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECLD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "INTEGRATED FORECASTING SYSTEM"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-12-15
!     ------------------------------------------------------------------

      USE YOECLD   , ONLY : CETA     ,RANVA    ,RANVB    ,RANVH    ,
     &            RCCA     ,RCCB     ,RCCC     ,RCFCT    ,RCLWMR   ,
     &            RCSCAL   ,RETAHB   ,RETAMB   ,RLOIA    ,RLOIB    ,
     &            RLOIC    ,RLOID    ,RLONIA   ,RLONIB   ,RRHH     ,
     &            RRHL     ,RRHM     ,RGAMMAS  ,REPSCR   ,REPSEC   ,
     &            LOMEGA

      IMPLICIT LOGICAL(L)

!      ----------------------------------------------------------------

      REAL PETA(KLEV)

!      ----------------------------------------------------------------

!*       1.    SET VALUES
!              ----------


      RANVA  = 2.0
      RANVB  = 0.3
      RANVH  = 0.4
      RCCA   = 0.125
      RCCB   = 1.5
      RCCC   = 0.8
      RCFCT  = 0.400
      RCSCAL = 1.0E+11

      RETAHB = 0.45
      RETAMB = 0.80

      RLOIA  = 1.0E+02
      RLOIB  =-10.00
      RLOIC  =-0.9
      RLOID  = 5.0

      RLONIA = -0.1
      RLONIB = -10.0

      RRHH   = 0.9
      RRHM   = 0.8
      RRHL   = 0.70

      RGAMMAS= 0.05
      RCLWMR = 1.E-04
      LOMEGA =.TRUE.

      REPSEC = 1.0E-12
      REPSCR = 1.0E-12

      DO JK=1,KLEV
        CETA(JK)=PETA(JK)
      ENDDO

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUCLD
