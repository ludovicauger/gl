!+ Store profile variables for transmittance calc.
!
SUBROUTINE PRFTAU &
(KNPF, SQWVAP, SQOZON, SQQ, SQQA, SQQO, XXM, XXW, XXO, XXC, KSAT,&
 xpath,temp,wmix,ozon,cldw)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
! Description:
! To calculate and store the profile variables required
! in subsequent transmittance calculations.
!
! Method:
!          J.R.EYRE       *ECMWF*        09/04/91.
!   
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!          13/8/92.  FOR VERSION 2.  MOVE OUTPUTS TO ARGUMENTS.
!          7/1/97    FOR VERSION 3. MODIFY WATER VAPOUR PREDICTORS
!          2/7/97    FOR VERSION 4. INCLUDE OZONE IN FULL
!         20/6/97    FOR VERSION 4  Modify for full ozone 
!         9/7/98     FOR version 5
!         20/8/99    Addedcloud liquid water (S. English)
!         18/8/99    Set top wv layer to ref profile (R. Saunders)
!         1/8/01    Optimisation (D. Salmond)
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
!
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jppf     ,&   ! Max no. profiles
  jplev    ,&   ! No. of pressure levels
  gravity  ,&   ! G (m/s^2)
  ! Imported Scalar Variables with intent (in):
  njplev   ,&   ! No. of pressure levels
  njpcofm  ,&   ! Mixed gas coeffs (max)
  njpcofw  ,&   ! Water vapour coeffs (max)
  njpcofo       ! Ozone coeffs (max)

  USE PRFCON , ONLY : &
  ! Imported Scalar Variables with intent (in):
  nlevw   ,&     ! Upper level for water vapour transmittance 
                 ! calculation (assumed transmittance=1. above this).
! Imported Array Variables with intent (in):
  xpres   ,&     ! Standard pressure levels for transmittance
                 ! (and, currently, radiative transfer)
                 ! calculation; from top down; in mb=hpa.
  xpres2  ,&     ! XPRES**2; in mb^2.
  dpres          ! Intervals between standard pressure levels in mb. 

  USE PRFREF , ONLY : &
  ! Imported Array Variables with intent (in):
  tref   ,&     ! Ref. temperature profile for humidity in K
  wref   ,&     ! Ref. specific humidity profile in kg/kg
  tozref ,&     ! Ref. temperature profile for ozone in K
  ozref         ! Reference ozone profile in ppmv

  IMPLICIT NONE

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: knpf         ! number of profiles
  INTEGER(KIND=JPIM), INTENT(in) :: ksat         ! satellite index (see RTTVI)

  ! Array  arguments with intent(out):
  REAL(KIND=JPRB), INTENT(out)    :: sqwvap(njplev,knpf)      ! sqrt(total column wv above each level)
  REAL(KIND=JPRB), INTENT(out)    :: sqozon(njplev,knpf)      ! sqrt(total column oz above each level)
  REAL(KIND=JPRB), INTENT(out)    :: sqq(njplev,knpf)         ! sqrt(sec(view path at surface))*sqwvap
  REAL(KIND=JPRB), INTENT(out)    :: sqqa(njplev,knpf)        ! sqwvap*path
  REAL(KIND=JPRB), INTENT(out)    :: sqqo(njplev,knpf)        ! sqrt(sec(view path at surface))*sqoozn
  REAL(KIND=JPRB), INTENT(out)    :: xxm(njplev,knpf,njpcofm)         ! funcs of profile for mixed gas calc.
  REAL(KIND=JPRB), INTENT(out)    :: xxw(njplev,knpf,njpcofw)         ! funcs of profile for water vap calc.
  REAL(KIND=JPRB), INTENT(out)    :: xxo(njplev,knpf,njpcofo)         ! funcs of profile for ozone calc.
  REAL(KIND=JPRB), INTENT(out)    :: xxc(njplev,knpf,1)         ! funcs of profile for cloud liquid calc.

 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: wmix(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: ozon(jplev,jppf)  ! Ozone profile in ppmv
 REAL(KIND=JPRB) :: cldw(jplev,jppf)  ! Cloud liquid water in kg/kg


  ! Local scalars:
  INTEGER(KIND=JPIM) :: jk
  INTEGER(KIND=JPIM) :: jl
  REAL(KIND=JPRB) :: DPPRT
  REAL(KIND=JPRB) :: DPPWP
  REAL(KIND=JPRB) :: DPPWR
  REAL(KIND=JPRB) :: DPPO
  REAL(KIND=JPRB) :: DPPOR
  REAL(KIND=JPRB) :: DPPRORT
  REAL(KIND=JPRB) :: OU
  REAL(KIND=JPRB) :: OUR


  ! Local arrays:
  REAL(KIND=JPRB) :: ZVAP(KNPF)
  REAL(KIND=JPRB) :: ZOZO(KNPF)
  REAL(KIND=JPRB) :: ZUMT  (0:NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZUMTO (0:NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZUMTP (0:NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZUMTPO(0:NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZUMWP (0:NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZUMOP (0:NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZIPRES(NJPLEV)
  REAL(KIND=JPRB) :: ZDT(NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZDW(NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZDTO(NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZDO(NJPLEV,KNPF)
  REAL(KIND=JPRB) :: ZDC(NJPLEV)
  REAL(KIND=JPRB) :: DELT  (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: DELTO (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: RATW  (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: RATO  (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: RATT  (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: RATTO (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: PWTR  (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: PWWR  (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: PUWOR (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: PWOR  (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: PWORTR(NJPLEV,KNPF)
  REAL(KIND=JPRB) :: DPP   (NJPLEV)
  REAL(KIND=JPRB) :: SUM1  (KNPF)
  REAL(KIND=JPRB) :: SUM2  (KNPF)
  REAL(KIND=JPRB) :: SUM3  (KNPF)
  REAL(KIND=JPRB) :: SUM4  (KNPF)
  REAL(KIND=JPRB) :: SUM5  (KNPF)
  REAL(KIND=JPRB) :: SUM6  (KNPF)
  REAL(KIND=JPRB) :: SUM7  (KNPF)
  REAL(KIND=JPRB) :: SUM8  (KNPF)
  REAL(KIND=JPRB) :: XTEMP,XTEMP2,XTEMP_SQRT,ZTEMP,ZTEMP2,ZTEMP3,YTEMP,YTEMP2,YTEMP3

!- End of header ------------------------------------------------------

  !     -----------------------------------------------------------------
  ! 1.   Interpolate profile to transmittance p-levels.
  !          not required yet.  input, trans and rt p-levels all same
  !
  !     -----------------------------------------------------------------
  ! 2.   Calculate variables for transmittance calculation.
  !               for each profile


  DPP(1)=(XPRES(1)-0.004985)*0.004985
  DPP(2)=(XPRES(1)-0.004985)*XPRES(1)
  DO JL=3,JPLEV
    DPP(JL)=(XPRES(JL-1)-XPRES(JL-2))*XPRES(JL-1)
  ENDDO

  SUM1(:)=0.
  SUM2(:)=0.
  SUM3(:)=0.
  SUM4(:)=0.
  SUM5(:)=0.
  SUM6(:)=0.
  SUM7(:)=0.
  SUM8(:)=0.


  DO JL=1,JPLEV
     !
     !* 0.1820 is constant in relationship between refractivity and
     ! absorption - see Liebe MPM 1989 Eq. 5a. 100*DPRES is the
     ! depth of the layer in Pascals. 4.329 converts dB to Np.
     ! Gravity is local g - DPRES/g = RHO.dZ where dZ is the depth
     ! of the layer in m and RHO is air density. This is required
     ! because the cloud absorption coefficient is Np.(gm^-3)^-1.km^-1
     ! so we must convert cloud input profile from kg.kg-1 to gm^-3
     ! and we must multiply by layer thickness in metres. 
     !
     zdc(jl)=0.1820*100.0*dpres(jl)/(4.3429*gravity)

     DO jk=1,knpf

        IF (JL == 1)THEN

!---------Set up profile variables for mixed gases----------------------

          RATT(JL,JK)  = TEMP(JL,JK)/TREF(JL,KSAT)
          DPPRT        = 0.

          SUM1(JK)     = SUM1(JK)+DPPRT
          PWTR(JL,JK)  = SUM1(JK)

!---------Set up profile variables for water vapour---------------------

          RATW (JL,JK) = WMIX(JL,JK)/WREF (JL,KSAT)
          DELT (JL,JK) = TEMP(JL,JK)-TREF  (JL,KSAT)

          DPPWP        = DPP(JL)*WMIX(JL,JK)
          DPPWR        = DPP(JL)*WREF(JL,KSAT)

          SUM2(JK)     = SUM2(JK)+DPPWP
          SUM3(JK)     = SUM3(JK)+DPPWR
          PWWR (JL,JK) = SUM2(JK)/SUM3(JK)

!---------Set up profile variables for ozone----------------------------

          RATO (JL,JK) = OZON(JL,JK)/OZREF(JL,KSAT)
          DELTO(JL,JK) = TEMP(JL,JK)-TOZREF(JL,KSAT)
          RATTO(JL,JK) = TEMP(JL,JK)/TOZREF(JL,KSAT)


          DPPO         = DPP(JL)*OZON(JL,JK)
          DPPOR        = DPP(JL)*OZREF(JL,KSAT)
          OU           = OZON(JL,JK)
          OUR          = OZREF(JL,KSAT)
          DPPRORT      =0.

          SUM4(JK)     = SUM4(JK)+OU
          SUM5(JK)     = SUM5(JK)+OUR
          PUWOR(JL,JK) = SUM4(JK)/SUM5(JK)
 
          SUM6(JK)     = SUM6(JK)+DPPO
          SUM7(JK)     = SUM7(JK)+DPPOR
          PWOR (JL,JK) = SUM6(JK)/SUM7(JK)

          SUM8(JK)     = SUM8(JK)+DPPRORT
          PWORTR(JL,JK)= SUM8(JK)

        ELSE IF (JL > 1)THEN

!---------Set up profile variables for mixed gases----------------------


          RATT(JL,JK) =(TEMP(JL,JK)+TEMP(JL-1,JK))/(TREF(JL,KSAT)  +TREF(JL-1,KSAT))
          DPPRT   =DPP(JL)*RATT(JL-1,JK)

          SUM1(JK) = SUM1(JK)+DPPRT
          PWTR(JL,JK)  = SUM1(JK)


!---------Set up profile variables for water vapour---------------------

          RATW(JL,JK) =(WMIX(JL,JK)+WMIX(JL-1,JK))/(WREF(JL,KSAT)  +WREF(JL-1,KSAT))
          DELT(JL,JK) =0.5*(TEMP(JL,JK)+TEMP(JL-1,JK)-TREF(JL,KSAT)  -TREF  (JL-1,KSAT))



          DPPWP   =DPP(JL)*0.5*(WMIX(JL,JK)+WMIX(JL-1,JK))
          DPPWR   =DPP(JL)*0.5*(WREF(JL,KSAT)+WREF(JL-1,KSAT))

          SUM2(JK) = SUM2(JK)+DPPWP
          SUM3(JK) = SUM3(JK)+DPPWR

          PWWR (JL,JK) = SUM2(JK)/SUM3(JK)

!---------Set up profile variables for ozone----------------------------

          RATO(JL,JK) =(OZON(JL,JK)+OZON(JL-1,JK))/(OZREF(JL,KSAT) +OZREF(JL-1,KSAT))
          DELTO(JL,JK)=0.5*(TEMP(JL,JK)+TEMP(JL-1,JK)-TOZREF(JL,KSAT)-TOZREF(JL-1,KSAT))
          RATTO(JL,JK)=(TEMP(JL,JK)+TEMP(JL-1,JK))/(TOZREF(JL,KSAT)+TOZREF(JL-1,KSAT))

          DPPO    =DPP(JL)*0.5*(OZON(JL,JK)+OZON(JL-1,JK))
          DPPOR   =DPP(JL)*0.5*(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))
          OU      =0.5*(OZON(JL,JK)+OZON(JL-1,JK))
          OUR     =0.5*(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))
          DPPRORT =DPP(JL)*DELTO(JL-1,JK)*RATO(JL-1,JK)

          SUM4(JK) = SUM4(JK)+OU
          SUM5(JK) = SUM5(JK)+OUR
          PUWOR(JL,JK) = SUM4(JK)/SUM5(JK)

          SUM6(JK) = SUM6(JK)+DPPO
          SUM7(JK) = SUM7(JK)+DPPOR
          PWOR (JL,JK) = SUM6(JK)/SUM7(JK)

          SUM8(JK) = SUM8(JK)+DPPRORT
          PWORTR(JL,JK)= SUM8(JK)

        ENDIF

     END DO
  END DO
  !
  DO jk=1,knpf
    do jl=1,NJPLEV
     ! ------------- Variables for mixed gas transmittances
     ! Base predictors from Matricardi 2000  
     XTEMP=XPATH(JK)*RATT(JL,JK)
     XTEMP_SQRT=SQRT(XPATH(JK))
     XXM(JL,JK,1) = XPATH(JK) 
     XXM(JL,JK,2) = XPATH(JK)*XPATH(JK)
     XXM(JL,JK,3) = XTEMP
     XXM(JL,JK,4) = XTEMP*RATT(JL,JK) 
     XXM(JL,JK,5) = RATT(JL,JK) 
     XXM(JL,JK,6) = RATT(JL,JK)*RATT(JL,JK) 
     XXM(JL,JK,7) = XPATH(JK)*PWTR(JL,JK) 
     XXM(JL,JK,8) = XPATH(JK)*PWTR(JL,JK)/RATT(JL,JK) 
     XXM(JL,JK,9) = XTEMP_SQRT
     XXM(JL,JK,10)= XTEMP_SQRT*SQRT(SQRT((PWTR(JL,JK))))

 
     !
     ! ------------  Variables for water vapour transmittance
     ! Base predictors from Matricardi 2000
     ZTEMP=XPATH(JK)*RATW(JL,JK)
     ZTEMP2=ZTEMP*ZTEMP
     ZTEMP3=ZTEMP*RATW(JL,JK)
     XXW(JL,JK,1)  = ZTEMP
     XXW(JL,JK,2)  = SQRT(ZTEMP)
     XXW(JL,JK,3)  = ZTEMP3/PWWR(JL,JK)
     XXW(JL,JK,4)  = ZTEMP*DELT(JL,JK)
     XXW(JL,JK,5)  = ZTEMP2
     XXW(JL,JK,6)  = XXW(JL,JK,2)*DELT(JL,JK)
     XXW(JL,JK,7)  = SQRT(XXW(JL,JK,2))
     XXW(JL,JK,8)  = XXW(JL,JK,2)*RATW(JL,JK)/PWWR(JL,JK)
     XXW(JL,JK,9)  = XXW(JL,JK,5)*ZTEMP
     XXW(JL,JK,10) = XXW(JL,JK,9)*ZTEMP
     XXW(JL,JK,11) = ZTEMP*DELT(JL,JK)*ABS(DELT(JL,JK))
     XXW(JL,JK,12) = (XPATH(JK)*PWWR(JL,JK))**4
     XXW(JL,JK,13) = (XPATH(JK)*PWWR(JL,JK))**2
     XXW(JL,JK,14) = ZTEMP3/RATT(JL,JK)
     XXW(JL,JK,15) = ZTEMP3/RATT(JL,JK)**4


     !
     ! ------------- Variables for ozone transmittance
     ! Base predictors Matricardi 2000 ... 
     YTEMP=XPATH(JK)*RATO(JL,JK)
     YTEMP2=YTEMP*YTEMP
     YTEMP3=YTEMP*RATO(JL,JK)
     XXO(JL,JK,1)  = YTEMP
     XXO(JL,JK,2)  = SQRT(YTEMP)
     XXO(JL,JK,3)  = YTEMP*DELTO(JL,JK)
     XXO(JL,JK,4)  = YTEMP2
     XXO(JL,JK,5)  = XXO(JL,JK,2)*DELTO(JL,JK)
     XXO(JL,JK,6)  = YTEMP3*PWOR(JL,JK)
     XXO(JL,JK,7)  = XXO(JL,JK,2)*RATO(JL,JK)/PWOR(JL,JK) 
     XXO(JL,JK,8)  = YTEMP*PWOR(JL,JK)/PUWOR(JL,JK)
     XXO(JL,JK,9)  = YTEMP*SQRT(XPATH(JK)*PWOR(JL,JK)) 
     XXO(JL,JK,10) = XPATH(JK)*PWOR(JL,JK)
     XXO(JL,JK,11) = (XPATH(JK)*PWOR(JL,JK))**2

     ! ------------- Variables for cloud liquid water transmittance
     xxc(JL,jk,1) = zdc(JL)*cldw(JL,jk)*xpath(jk)
     ! Average cloud absorption over layer here.
     if(jl > 1)xxc(jl,jk,1) = 0.5*(xxc(jl,jk,1)+zdc(jl)*cldw(jl-1,jk)*xpath(jk))
    ENDDO
  ENDDO
  
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRFTAU
