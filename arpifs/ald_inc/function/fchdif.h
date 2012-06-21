C     ------------------------------------------------------------------
C
C*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: vertical   dependency
C
      PDILEV(KL)=SLEVDH/MIN(SLEVDH,(STPRE(KL)/VP00))
C
C     ------------------------------------------------------------------
C
C*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: horizontal dependency
C
      BDISPE(KX,KY)=MAX(0.,( (SQRT(FLOAT(KX)**2/FLOAT(NMSMAX)**2
     +            + FLOAT(KY)**2/FLOAT(NSMAX)**2)-FRANDH )
     +            /        ( 1.-FRANDH )))**REXPDH
C     ------------------------------------------------------------------

