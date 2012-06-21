      SUBROUTINE SUSOIL

!     ------------------------------------------------------------------

!**   *SUSOIL* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOESOIL*

!     A.C.M. BELJAARS         E.C.M.W.F.      89/11/02


!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOESOIL*

!     INTERFACE.
!     ----------

!     CALL *SUSOIL* FROM *SUPHEC*


!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!        *CPTAVE* IS CALLED TO GET SOIL VALUES FOR EACH OF 3 BROAD
!                                     TEXTURAL CLASSES

!     REFERENCE.
!     ----------

!     MODIFICATIONS
!     -------------
!     J.-J. MORCRETTE         E.C.M.W.F.      91/07/14
!     P. VITERBO              E.C.M.W.F.       8/10/93
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RPI      ,RTT
      USE YOESOIL  , ONLY : RRCSOIL  ,RCTDIF1  ,RCTDIF2  ,RCTDIF3  ,
     &            RCTDIFW  ,RWB      ,RCWPSIS  ,RWCONS   ,RWSAT    ,
     &            RWCAP    ,RWPWP    ,RSIMP    ,RLICE    ,RGH2O    ,
     &            RQWEVAP  ,RQWSBCR  ,RQSNCR   ,RWLMAX   ,RPSFR    ,
     &            RTF1     ,RTF2     ,RTF3     ,RTF4     ,RDARSICE ,
     &            RDANSICE ,RRCSICE  ,RDFSICE  ,RDAT     ,RDAW

      PARAMETER (JPTEXT=3)
      REAL ZTHECAP(JPTEXT),ZTHEPWP(JPTEXT),ZTHESAT(JPTEXT),
     &     ZWB(JPTEXT),ZWCONS(JPTEXT),ZWPSIS(JPTEXT)
!     ------------------------------------------------------------------

!*         1.     SET CONSTANTS
!                 -------------

      RLICE  =0.3
      RGH2O  =4.18E6
      RQSNCR =1./0.015
      RWLMAX =2.E-4
      RPSFR=2.

!     LAND SURFACE CONSTANTS

      CALL CPTAVE(ZTHESAT,ZTHECAP,ZTHEPWP,ZWCONS,ZWPSIS,ZWB,JPTEXT)

!     CONSTANTS DEFINING SOIL DISCRETIZATION

      RDAT(1)=0.07
      RDAT(2)=0.21
      RDAT(3)=0.72
      RDAT(4)=1.89
      RDAW(1)=RDAT(1)
      RDAW(2)=RDAT(2)
      RDAW(3)=RDAT(3)
      RDAW(4)=RDAT(4)

!     CONSTANTS FOR HYDRAULIC DIFFUSIVITY AND HYDRAULIC CONDUCTIVITY

!        MEDIUM SOIL TYPE VALUES ARE CHOSEN EVERYWHERE

      RWB=ZWB(2)
      RWCONS=ZWCONS(2)
      RCWPSIS=ZWPSIS(2)

!     CONSTANTS FOR DEFINING THE SOIL WATER HOLDING CHARACTERISTICS

!        MEDIUM SOIL TYPE VALUES ARE CHOSEN EVERYWHERE

      RWSAT=RDAW(1)*ZTHESAT(2)
      RWCAP=RDAW(1)*ZTHECAP(2)
      RWPWP=RDAW(1)*ZTHEPWP(2)

      RQWEVAP=1./(RWCAP-RWPWP)
      RQWSBCR=RPI/(RWCAP*1.6)

!     CONSTANTS FOR THERMAL DIFFUSIVITY

!     VALUES TAKEN FROM MCCUMBER AND PIELKE, 1980

      ZCT1=418.
      ZCT2=2.7
      ZCT3=5.1
      ZCT4=0.171

      ZTCON1=ZCT1*EXP(-2.-ZCT2)
      ZTCON2=-1./LOG(10.)
      RCTDIF1=ZTCON1*(ABS(RCWPSIS))**ZTCON2
      RCTDIF2=RWB*ZTCON2
      RCTDIF3=ZCT4
      RCTDIFW=RWSAT*(RCTDIF3/ZTCON1)**(LOG(10.)/RWB)
     &            *(ABS(RCWPSIS))**(1./RWB)

!     SOIL HEAT CAPACITY

!     SET TO A CONSTANT REPRESENTATIVE OF THE VALUE AT FIELD CAPACITY

      ZRCGDRY=1.6E6
      RRCSOIL=(1-RWSAT/RDAW(1))*ZRCGDRY+(RWCAP/RDAW(1))*RGH2O

!     FORWARD TIMESTEP WEIGHTING FACTOR FOR TIME INTEGRATION

      RSIMP=1.

!     CONSTANTS FOR SOIL WATER FREEZING

      RTF1=RTT+1.
      RTF2=RTT-3.
      RTF3=0.5*(RTF1+RTF2)
      RTF4=RPI/(RTF1-RTF2)

!     SEA ICE RELATED CONSTANTS

      RDARSICE=2.5
      RDANSICE=1.
      RRCSICE=1.884E06
      ZK=2.03
      RDFSICE=ZK/RRCSICE

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSOIL
