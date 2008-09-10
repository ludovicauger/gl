      SUBROUTINE CDIV(AR,AI,BR,BI,CR,CI)
      REAL             AR,AI,BR,BI,CR,CI
c
c     complex division, (cr,ci) = (ar,ai)/(br,bi)
c
      REAL             S,ARS,AIS,BRS,BIS
      S = ABS(BR) + ABS(BI)
      ARS = AR/S
      AIS = AI/S
      BRS = BR/S
      BIS = BI/S
      S = BRS**2 + BIS**2
      CR = (ARS*BRS + AIS*BIS)/S
      CI = (AIS*BRS - ARS*BIS)/S
      RETURN
      END
