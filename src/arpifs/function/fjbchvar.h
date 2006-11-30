#ifdef DOC
!     ------------------------------------------------------------------
!     Functions needed for the background dependent change 
!     of humidity control variable
!
!     Elias Holm    02-08-30:  Original
!     Elias Holm    03-12-05:  Functions made vertical resolution
!                              independent and coefficient setup
!                              moved to sujbchvar.F90
!     Elias Holm    04-01-23:  Changed name from fqchvar to fjbchvar
!                              and added functions for ozone
!     ------------------------------------------------------------------
#endif

INTEGER(KIND=JPIM) :: KILEV
REAL(KIND=JPRB) :: PRH, POZONE
REAL(KIND=JPRB) :: FQT, FQSIGMA, FQP, FQM, FQR 
REAL(KIND=JPRB) :: FO3SIGMA, FO3

#ifdef DOC
!     Humidity-temperature coupling (e. g. none in stratosphere)
#endif
FQT(KILEV)=RQT(KILEV)

#ifdef DOC
!     Normalization coefficients for background humidity
!     Inputs: kilev = model level
!             prh   = relative humidity
!     Note: Multiplied by 2 to get magnitude closer to ob/bg statistics
#endif
FQR(KILEV,PRH)=MAX(PRH,0.1_JPRB*RHMIN(KILEV))
FQM(KILEV,PRH)=MIN(FQR(KILEV,PRH), 1._JPRB)
FQP(KILEV,PRH)=MAX(FQR(KILEV,PRH)-1._JPRB, 0._JPRB)
FQSIGMA(KILEV,PRH) = 2.0_JPRB&
                &  *( FQP(KILEV,PRH)&
                &    +FQM(KILEV,PRH)*( RHSTD(KILEV,0)&
                &    +FQM(KILEV,PRH)*( RHSTD(KILEV,1)&
                &    +FQM(KILEV,PRH)*( RHSTD(KILEV,2)&
                &    +FQM(KILEV,PRH)*( RHSTD(KILEV,3)&
                &    +FQM(KILEV,PRH)*( RHSTD(KILEV,4)))))))

#ifdef DOC
!     Normalization coefficients for background ozone
!     Inputs: kilev    = model level
!             pozone   = ozone mass mixing ratio
!     Note: A special treatment is needed for low ozone due
!           to patches of constant low values  
#endif
FO3(KILEV,POZONE)= MAX(POZONE,O3MIN(KILEV))
FO3SIGMA(KILEV,POZONE) =  FO3(KILEV,POZONE)*( O3STD(KILEV,0)& 
                 &       +FO3(KILEV,POZONE)*( O3STD(KILEV,1)&
                 &       +FO3(KILEV,POZONE)*( O3STD(KILEV,2)&
                 &       +FO3(KILEV,POZONE)*( O3STD(KILEV,3)&
                 &       +FO3(KILEV,POZONE)*( O3STD(KILEV,4))))))
