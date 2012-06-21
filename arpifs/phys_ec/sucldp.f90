      SUBROUTINE SUCLDP


!**** *SUCLDP*   - INITIALIZE COMMON YOECLD CONTROLLING *CLOUDSC*

!     PURPOSE.
!     --------
!           INITIALIZE YOECLDP

!**   INTERFACE.
!     ----------
!        CALL *SUCLDP* FROM *SUPHEC*
!              ------        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECLDP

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
!        C.JAKOB   *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-02-07
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG
      USE YOECLDP  , ONLY : RAMID    ,RCLDIFF  ,RCLCRIT  ,RKCONV   ,
     &            RPRC1    ,RPRC2    ,RCLDMAX  ,RPECONS  ,RTAUMEL  ,
     &            RENTRTU  ,RENTRRA  ,RAMIN    ,RLMIN



!*       1.    SET VALUES
!              ----------


      RAMID=0.8
      RCLDIFF=1.E-6

      RCLCRIT=0.3E-3
      RKCONV=1.E-4
      RPRC1=100.
      RPRC2=0.5
      RCLDMAX=5.E-3

      RPECONS=5.44E-4/RG
      RTAUMEL=5.*3.6E3

      RENTRTU=0.5
      RENTRRA=0.5

      RAMIN=1.E-8
      RLMIN=1.E-8

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUCLDP
      
