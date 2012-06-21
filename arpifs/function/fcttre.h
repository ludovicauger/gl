!*
!     ------------------------------------------------------------------
#ifdef DOC

!     This COMDECK includes the Thermodynamical functions for the cy39
!       ECMWF Physics package.
!       Consistent with YOMCST Basic physics constants, assuming the
!       partial pressure of water vapour is given by a first order
!       Taylor expansion of Qs(T) w.r.t. to Temperature, using constants
!       in YOETHF
!       Two sets of functions are available. In the first set only the
!       cases water or ice are distinguished by temperature.  This set 
!       consists of the functions FOEDELTA,FOEEW,FOEDE and FOELH.
!       The second set considers, besides the two cases water and ice 
!       also a mix of both for the temperature range RTICE < T < RTWAT.
!       This set contains FOEALFA,FOEEWM,FOEDEM,FOELDCPM and FOELHM.

!       Depending on the consideration of mixed phases either the first 
!       set (e.g. surface, post-processing) or the second set 
!       (e.g. clouds, condensation, convection) should be used.

!     ------------------------------------------------------------------
!     *****************************************************************

!                NO CONSIDERATION OF MIXED PHASES

!     *****************************************************************
#endif
      REAL FOEDELTA
      REAL PTARE
      FOEDELTA (PTARE) = MAX (0.,SIGN(1.,PTARE-RTT))
#ifdef DOC

!                  FOEDELTA = 1    water
!                  FOEDELTA = 0    ice

!     THERMODYNAMICAL FUNCTIONS .

!     Pressure of water vapour at saturation
!        INPUT : PTARE = TEMPERATURE
#endif
      REAL FOEEW,FOEDE,FOEDESU,FOELH,FOELDCP
      FOEEW ( PTARE ) = R2ES*EXP (
     &   (R3LES*FOEDELTA(PTARE)+R3IES*(1.-FOEDELTA(PTARE)))*(PTARE-RTT)
     & / (PTARE-(R4LES*FOEDELTA(PTARE)+R4IES*(1.-FOEDELTA(PTARE)))))

      FOEDE ( PTARE ) = 
     &   (FOEDELTA(PTARE)*R5ALVCP+(1.-FOEDELTA(PTARE))*R5ALSCP)
     & / (PTARE-(R4LES*FOEDELTA(PTARE)+R4IES*(1.-FOEDELTA(PTARE))))**2

      FOEDESU ( PTARE ) = 
     &   (FOEDELTA(PTARE)*R5LES+(1.-FOEDELTA(PTARE))*R5IES)
     & / (PTARE-(R4LES*FOEDELTA(PTARE)+R4IES*(1.-FOEDELTA(PTARE))))**2

      FOELH ( PTARE ) =
     &          FOEDELTA(PTARE)*RLVTT + (1.-FOEDELTA(PTARE))*RLSTT

      FOELDCP ( PTARE ) = 
     &          FOEDELTA(PTARE)*RALVDCP + (1.-FOEDELTA(PTARE))*RALSDCP
#ifdef DOC

!     *****************************************************************

!           CONSIDERATION OF MIXED PHASES

!     *****************************************************************

!     FOEALFA is calculated to distinguish the three cases:

!                       FOEALFA=1            water phase
!                       FOEALFA=0            ice phase
!                       0 < FOEALFA < 1      mixed phase

!               INPUT : PTARE = TEMPERATURE
#endif
      REAL FOEALFA
      FOEALFA (PTARE) = MIN(1.,((MAX(RTICE,MIN(RTWAT,PTARE))-RTICE)
     &  /(RTWAT-RTICE))**2) 

#ifdef DOC

!     Pressure of water vapour at saturation
!        INPUT : PTARE = TEMPERATURE
#endif
      REAL FOEEWM,FOEDEM,FOELDCPM,FOELHM
      FOEEWM ( PTARE ) = R2ES *
     &      (FOEALFA(PTARE)*EXP(R3LES*(PTARE-RTT)/(PTARE-R4LES))+
     &   (1.-FOEALFA(PTARE))*EXP(R3IES*(PTARE-RTT)/(PTARE-R4IES)))

      FOEDEM ( PTARE ) = FOEALFA(PTARE)*R5ALVCP*(1./(PTARE-R4LES)**2)+
     &              (1.-FOEALFA(PTARE))*R5ALSCP*(1./(PTARE-R4IES)**2)

      FOELDCPM ( PTARE ) = FOEALFA(PTARE)*RALVDCP+
     &             (1.-FOEALFA(PTARE))*RALSDCP

      FOELHM ( PTARE ) =
     &          FOEALFA(PTARE)*RLVTT+(1.-FOEALFA(PTARE))*RLSTT
#ifdef DOC
!     ------------------------------------------------------------------
!     *****************************************************************

!           CONSIDERATION OF DIFFERENT MIXED PHASE FOR CONV

!     *****************************************************************

!     FOEALFCU is calculated to distinguish the three cases:

!                       FOEALFCU=1            water phase
!                       FOEALFCU=0            ice phase
!                       0 < FOEALFCU < 1      mixed phase

!               INPUT : PTARE = TEMPERATURE
#endif
      REAL FOEALFCU 
      FOEALFCU (PTARE) = MIN(1.,((MAX(RTICECU,MIN(RTWAT,PTARE))
     & -RTICECU)/(RTWAT-RTICECU))**2) 

#ifdef DOC

!     Pressure of water vapour at saturation
!        INPUT : PTARE = TEMPERATURE
#endif
      REAL FOEEWMCU,FOEDEMCU,FOELDCPMCU,FOELHMCU
      FOEEWMCU ( PTARE ) = R2ES *
     &      (FOEALFCU(PTARE)*EXP(R3LES*(PTARE-RTT)/(PTARE-R4LES))+
     &   (1.-FOEALFCU(PTARE))*EXP(R3IES*(PTARE-RTT)/(PTARE-R4IES)))

      FOEDEMCU ( PTARE )=FOEALFCU(PTARE)*R5ALVCP*(1./(PTARE-R4LES)**2)+
     &              (1.-FOEALFCU(PTARE))*R5ALSCP*(1./(PTARE-R4IES)**2)

      FOELDCPMCU ( PTARE ) = FOEALFCU(PTARE)*RALVDCP+
     &             (1.-FOEALFCU(PTARE))*RALSDCP

      FOELHMCU ( PTARE ) =
     &          FOEALFCU(PTARE)*RLVTT+(1.-FOEALFCU(PTARE))*RLSTT
!     ------------------------------------------------------------------










