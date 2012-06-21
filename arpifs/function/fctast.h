C      -----------------------------------------------------------
C
C - Astronomical functions
C you will find the description in the annex 1 of the documentation
C RRS is the distance Sun-Earth
C RDS is the declination of the Earth
C RET is the equation of time
C
C Orbit of the earth
      RTETA(PTIME)=PTIME/(RDAY*365.25)
      REL(PTETA)=1.7535+6.283076*PTETA
      REM(PTETA)=6.240075+6.283020*PTETA
      RRS(PTETA)=REA*(1.0001-0.0163*SIN(REL(PTETA))
     S           +0.0037*COS(REL(PTETA)))
C Relative movement Sun/Earth
      RLLS(PTETA)=4.8951+6.283076*PTETA
      RLLLS(PTETA)=4.8952+6.283320*PTETA-0.0075*SIN(REL(PTETA))
     S          -0.0326*COS(REL(PTETA))-0.0003*SIN(2.*REL(PTETA))
     S          +0.0002*COS(2.*REL(PTETA))
      RDS(PTETA)=ASIN(SIN(REPSM)*SIN(RLLLS(PTETA)))
      RET(PTETA)=591.8*SIN(2.*RLLS(PTETA))-459.4*SIN(REM(PTETA))
     S   +39.5*SIN(REM(PTETA))*COS(2.*RLLS(PTETA))
     S   -12.7*SIN(4.*RLLS(PTETA))-4.8*SIN(2.*REM(PTETA))
C    -------------------------------------------------------------
