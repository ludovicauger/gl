      SUBROUTINE SUVEG

!     ------------------------------------------------------------------

!**   *SUVEG* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOEVEG*

!     A.C.M. BELJAARS         E.C.M.W.F.       2/11/89

!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOEVEG*

!     INTERFACE.
!     ----------

!          CALL *SUVEG* FROM *SUPHEC*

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


      USE YOEVEG   , ONLY : RCVA     ,RCVB     ,RCVC     ,RCVBC    ,
     &            RVLT     ,RVXPKLT  ,RVXMKLT  ,RVKC     ,RVABC    ,
     &            RVRAD    ,RVINTER  ,RVZ0SN   ,RCEPSW   ,REPSR    ,
     &            REPEVAP  ,RVROOTSA

!     ------------------------------------------------------------------

!*         1.     SET FIRST SET OF CONSTANTS
!                 --------------------------

      RVROOTSA(1)=0.33
      RVROOTSA(2)=0.33
      RVROOTSA(3)=0.33
      RVROOTSA(4)=0.

      RVRAD  =0.5
      RVINTER=0.5

      RCVA    =5000.
      RCVB    =10.
      RCVC    =240.
      ZVK    =0.9
      RVLT   =4.

      RCVBC   =RCVB*RCVC
      RCVKLT  =ZVK*RVLT
      RVXPKLT=EXP(RCVKLT)
      RVXMKLT=EXP(-RCVKLT)
      RVKC   =ZVK*RCVC
      RVABC  =(RCVA+RCVBC)/RCVC

      RVZ0SN = 1.
!     ------------------------------------------------------------------

!*         2.     SET OTHER CONSTANTS
!                 -------------------

      RCEPSW  =1.E-3
      REPSR  =1.E-10
      REPEVAP=1.E-10

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUVEG
