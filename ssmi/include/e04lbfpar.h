C common eo4lbfpar
C     see NAg documentation      
C
      INTEGER NIMPRES, NSIM, NIBOUND 
      REAL DXMIN, DF1, ETA
      REAL RUBOUND(JPNX), RLBOUND(JPNX)
C
      COMMON /CE04LBF / NIMPRES, NSIM, NIBOUND, 
     .                  DXMIN, DF1, ETA,
     .                  RUBOUND, RLBOUND 
C
