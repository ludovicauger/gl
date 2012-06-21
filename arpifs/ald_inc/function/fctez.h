C ---------------------------------------------------------------
#ifdef DOC
C
C These functions are used to compute the relaxation coefficient:
C
C FEZBP and FEZBM are the profiles of the relaxation coefficient
C
C FEZE is the exponent e of z**e=x**e+y**e
#endif
      FEZBP(PZ,PEPA)=(PEPA+1.)*PZ**PEPA-PEPA*PZ**(PEPA+1.)
C
      FEZBM(PZ,PEPA)=1.-(PEPA+1.)*(1.-PZ)**PEPA
     1               +PEPA*(1.-PZ)**(PEPA+1.)
C
      FEZE(PZ,PALP,KNA,KMA)=1./(PALP*(PZ**KNA)*((1.-PZ)**KMA))
C ------------------------------------------------------------------
