!--Statement Function---
REAL(KIND=JPRB) :: ZFRIZ, AAA
#ifdef RS6K
  ZFRIZ(AAA)=FRIZ(AAA)
#else
  ZFRIZ(AAA)=INT(AAA)
#endif
