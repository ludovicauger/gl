C*
C     ------------------------------------------------------------------
#ifdef DOC
C
C     This COMDECK includes the Thermodynamical functions for the cy39
C       ECMWF Physics package.
C       Consistent with YOMCST Basic physics constants, assuming the
C       partial pressure of water vapour is given by a first order
C       Taylor expansion of Qs(T) w.r.t. to Temperature, using constants
C       in YOETHF
C       Two sets of functions are available. In the first set only the
C       cases water or ice are distinguished by temperature.  This set 
C       consists of the functions FOEDELTA,FOEEW,FOEDE and FOELH.
C       The second set considers, besides the two cases water and ice 
C       also a mix of both for the temperature range RTICE < T < RTWAT.
C       This set contains FOEALFA,FOEEWM,FOEDEM,FOELDCPM and FOELHM.
C
C       Depending on the consideration of mixed phases either the first 
C       set (e.g. surface, post-processing) or the second set 
C       (e.g. clouds, condensation, convection) should be used.
C       
C     ------------------------------------------------------------------
C     *****************************************************************
C
C                NO CONSIDERATION OF MIXED PHASES
C
C     *****************************************************************
#endif
C
      FOEDELTA (PTARG) = MAX (0.,SIGN(1.,PTARG-RTT))
#ifdef DOC
C
C                  FOEDELTA = 1    water
C                  FOEDELTA = 0    ice
C
C     THERMODYNAMICAL FUNCTIONS .
C
C     Pressure of water vapour at saturation
C        INPUT : PTARG = TEMPERATURE
#endif
C
      FOEEW ( PTARG ) = R2ES*EXP (
     S   (R3LES*FOEDELTA(PTARG)+R3IES*(1.-FOEDELTA(PTARG)))*(PTARG-RTT)
     S / (PTARG-(R4LES*FOEDELTA(PTARG)+R4IES*(1.-FOEDELTA(PTARG)))))
C
      FOEDE ( PTARG ) = 
     S   (FOEDELTA(PTARG)*R5ALVCP+(1.-FOEDELTA(PTARG))*R5ALSCP)
     S / (PTARG-(R4LES*FOEDELTA(PTARG)+R4IES*(1.-FOEDELTA(PTARG))))**2
C
      FOEDESU ( PTARG ) = 
     S   (FOEDELTA(PTARG)*R5LES+(1.-FOEDELTA(PTARG))*R5IES)
     S / (PTARG-(R4LES*FOEDELTA(PTARG)+R4IES*(1.-FOEDELTA(PTARG))))**2
C
      FOELH ( PTARG ) =
     S          FOEDELTA(PTARG)*RLVTT + (1.-FOEDELTA(PTARG))*RLSTT
C
      FOELDCP ( PTARG ) = 
     S          FOEDELTA(PTARG)*RALVDCP + (1.-FOEDELTA(PTARG))*RALSDCP
#ifdef DOC
C
C     *****************************************************************
C
C           CONSIDERATION OF MIXED PHASES
C
C     *****************************************************************
C 
C     FOEALFA is calculated to distinguish the three cases:
C
C                       FOEALFA=1            water phase
C                       FOEALFA=0            ice phase
C                       0 < FOEALFA < 1      mixed phase
C
C               INPUT : PTARG = TEMPERATURE
#endif
C
      FOEALFA (PTARG) = MIN(1.,((MAX(RTICE,MIN(RTWAT,PTARG))-RTICE)
     S  /(RTWAT-RTICE))**2) 
C
#ifdef DOC
C
C     Pressure of water vapour at saturation
C        INPUT : PTARG = TEMPERATURE
#endif
C      
      FOEEWM ( PTARG ) = R2ES *
     S      (FOEALFA(PTARG)*EXP(R3LES*(PTARG-RTT)/(PTARG-R4LES))+
     S   (1.-FOEALFA(PTARG))*EXP(R3IES*(PTARG-RTT)/(PTARG-R4IES)))
C
      FOEDEM ( PTARG ) = FOEALFA(PTARG)*R5ALVCP*(1./(PTARG-R4LES)**2)+
     S              (1.-FOEALFA(PTARG))*R5ALSCP*(1./(PTARG-R4IES)**2)
C
      FOELDCPM ( PTARG ) = FOEALFA(PTARG)*RALVDCP+
     S             (1.-FOEALFA(PTARG))*RALSDCP
C
      FOELHM ( PTARG ) =
     S          FOEALFA(PTARG)*RLVTT+(1.-FOEALFA(PTARG))*RLSTT
C     ------------------------------------------------------------------
