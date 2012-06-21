      SUBROUTINE SUVDF

!     ------------------------------------------------------------------

!**   *SUVDF* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOEVDF*

!     A.C.M. BELJAARS         E.C.M.W.F.       2/11/89

!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOEVDF*

!     INTERFACE.
!     ----------

!     CALL *SUVDF* FROM *SUPHEC*


!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     NONE.

!     REFERENCE.
!     ----------

!     MODIFICATIONS
!     -------------
!     J.-J. MORCRETTE         E.C.M.W.F.      91/07/14
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RTT
      USE YOEVDF   , ONLY : RLAM     ,RKAP     ,RCHAR    ,RVDIFTS  ,
     &            RTFREEZ  ,RZ0ICE   ,REPDU2   ,REPUST   ,RSEZ0H   ,
     &            RSEZ0Q   ,RNUM     ,RNUH     ,RNUQ     ,RENTR    ,
     &            RPAR     ,RPAR1    ,RPARSRF  ,RPARZI   ,RLAMSK   ,
     &            LELWDD

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*         1.     SET FIRST SET OF CONSTANTS
!                 --------------------------


      RLAM   =150.
      RKAP   =0.4
      RCHAR  =0.018
      RVDIFTS=1.5
      RTFREEZ= RTT - 1.7
      RZ0ICE =0.001

!     ------------------------------------------------------------------

!*         2.      SET OTHER CONSTANTS
!                  -------------------


      CEPZ0O=2.
      REPDU2 =(0.1)**2
      REPUST=0.0001
      RSEZ0H=1.4E-5
      RSEZ0Q=1.3E-4

!     KINEMATIC VISCOSITY OF AIR

      ZNU   =1.5E-5
      RNUM  =0.11*ZNU
      RNUH  =0.40*ZNU
      RNUQ  =0.62*ZNU

!     ENTRAINMENT PARAMETRIZATION

      RENTR=0.20
      RPAR=2.
      RPAR1=0.6
      RPARSRF=0.1
      RPARZI=1000.

!     COMPUTATION OF SKIN TEMPERATURE

      RLAMSK=15.
      LELWDD=.FALSE.

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUVDF
