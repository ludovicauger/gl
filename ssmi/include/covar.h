C common covar.h
C     CX=X covariance matrix, CY=observation covariance matrix
C     SDX:standard deviation of background errors
C     SDE:standard deviation of obs/radiative transfer errors
C     SDX2:variance of background errors
C     SDE2:variance of obs/radiative transfer errors
C
      REAL  SDX(JPNX), CX(JPNX,JPNX), SDE(JPCHAN)
      REAL  SDX2(JPNX), SDE2(JPCHAN)
C     C1=CX(-1) , E1=CY(-1)
      REAL C1(JPNX,JPNX), E1(JPCHAN,JPCHAN)
C
      COMMON /COVAR/ SDX, CX , SDE, SDX2, SDE2
      COMMON /COVAR1/ C1, E1      
      
