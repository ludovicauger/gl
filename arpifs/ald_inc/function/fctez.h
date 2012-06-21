! ---------------------------------------------------------------
#ifdef DOC
!
! These functions are used to compute the relaxation coefficient:
!
! FEZBP and FEZBM are the profiles of the relaxation coefficient
!
! FEZE is the exponent e of z**e=x**e+y**e
#endif
!
REAL_B :: FEZBP, FEZBM, FEZE
REAL_B :: PZ, PEPA, PALP
INTEGER_M :: KNA, KMA
!
FEZBP(PZ,PEPA)=(PEPA+_ONE_)*PZ**PEPA-PEPA*PZ**(PEPA+_ONE_)
!
FEZBM(PZ,PEPA)=_ONE_-(PEPA+_ONE_)*(_ONE_-PZ)**PEPA &
              &+PEPA*(_ONE_-PZ)**(PEPA+_ONE_)
!
FEZE(PZ,PALP,KNA,KMA)=_ONE_/(PALP*(PZ**KNA)*((_ONE_-PZ)**KMA))
! ------------------------------------------------------------------

