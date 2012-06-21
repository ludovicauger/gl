
      MODULE QTABDATA

!     Paramters which define the model function table

      INTEGER, PARAMETER :: nWsStep=250 
      INTEGER, PARAMETER :: nWdStep=145
      INTEGER, PARAMETER :: nThetaStep=51
      LOGICAL, PARAMETER :: LQTABLE=.TRUE.

!     The table and associated parameters

      REAL :: table(nWsStep,nWdStep,nThetaStep,2)
!!    REAL :: xtable(nWsStep,nWdStep,nThetaStep*10,2)
      REAL :: WsStep, WdStep, ThetaStep
      REAL :: WsMin, WsMax, WdMin, WdMax, ThetaMin, ThetaMax
	
!     Sigma0 Noise Table

      REAL :: NOISE(2400)

      END MODULE QTABDATA
