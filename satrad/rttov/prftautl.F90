!+ Tangent linear to store profile variables for transmittance calc.
!
SUBROUTINE PRFTAUTL &
(knpf, sqwvap, sqozon, sqq, sqqa, sqqo, xxm, xxw, xxo, xxc,          &
 sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d, xxm_d, xxw_d, xxo_d, xxc_d, ksat,&
 xpath,temp,temp_d,wmix,wmix_d,ozon,ozon_d,cldw)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
! Description:
! TL of routine to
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
!          1/8/01    Optimisation (D. Salmond)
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
  jppf   ,&     ! Max no. profiles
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
  ! Array  arguments with intent(in):
  ! Forward model
  REAL(KIND=JPRB), INTENT(in) :: sqwvap_d(njplev,knpf)! SQRT of total column water
                                          !     vapour above each level
  REAL(KIND=JPRB), INTENT(in) :: sqozon_d(njplev,knpf)! SQRT of total column ozone 
                                          !     above each level
  REAL(KIND=JPRB), INTENT(in) :: sqq_d(njplev,knpf)  ! SQRT of secant
  REAL(KIND=JPRB), INTENT(in) :: sqqa_d(njplev,knpf) ! SQWVAP*PATH 
  REAL(KIND=JPRB), INTENT(in) :: sqqo_d(njplev,knpf) ! SQOZON * SQRT of secant
  REAL(KIND=JPRB), INTENT(in) :: xxm_d(njplev,knpf,njpcofm) ! Func. of profile for MxG
  REAL(KIND=JPRB), INTENT(in) :: xxw_d(njplev,knpf,njpcofw) ! ..... for water vapour
  REAL(KIND=JPRB), INTENT(in) :: xxo_d(njplev,knpf,njpcofo) ! ..... for ozone 
  REAL(KIND=JPRB), INTENT(in) :: xxc_d(njplev,knpf,1)       ! ..... for cloud liquid water
  INTEGER(KIND=JPIM), INTENT(in) :: KSAT

  ! Array  arguments with intent(out):
  ! Tangent linear
  REAL(KIND=JPRB), INTENT(out) :: sqwvap(njplev,knpf)! SQRT of total column water
                                          !     vapour above each level
  REAL(KIND=JPRB), INTENT(out) :: sqozon(njplev,knpf)! SQRT of total column ozone 
                                          !     above each level
  REAL(KIND=JPRB), INTENT(out) :: sqq(njplev,knpf)   ! SQRT of secant
  REAL(KIND=JPRB), INTENT(out) :: sqqa(njplev,knpf)  ! SQWVAP*PATH  (used for amsu)
  REAL(KIND=JPRB), INTENT(out) :: sqqo(njplev,knpf)  ! SQOZON * SQRT of secant
  REAL(KIND=JPRB), INTENT(out) :: xxm(njplev,knpf,njpcofm) ! Func. of profile for MxG
  REAL(KIND=JPRB), INTENT(out) :: xxw(njplev,knpf,njpcofw) ! ...... for water vapour
  REAL(KIND=JPRB), INTENT(out) :: xxo(njplev,knpf,njpcofo) ! ...... for ozone 
  REAL(KIND=JPRB), INTENT(out) :: xxc(njplev,knpf,1)       ! ...... for cloud liquid water

 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: temp_d(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: wmix(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: wmix_d(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: ozon(jplev,jppf)  ! Ozone profile in ppmv
 REAL(KIND=JPRB) :: ozon_d(jplev,jppf)  ! Ozone profile in ppmv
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
  REAL(KIND=JPRB)    :: DPPWP_D
  REAL(KIND=JPRB)    :: DPPWR_D
  REAL(KIND=JPRB)    :: OU_D
  REAL(KIND=JPRB)    :: OUR_D
  REAL(KIND=JPRB)    :: DPPO_D
  REAL(KIND=JPRB)    :: DPPOR_D

  ! Local arrays:
  REAL(KIND=JPRB) :: zdc(njplev)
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
  REAL(KIND=JPRB) :: SUM2_D (KNPF)
  REAL(KIND=JPRB) :: SUM3_D (KNPF)
  REAL(KIND=JPRB) :: SUM4_D (KNPF)
  REAL(KIND=JPRB) :: SUM5_D (KNPF)
  REAL(KIND=JPRB) :: SUM6_D (KNPF)
  REAL(KIND=JPRB) :: SUM7_D (KNPF)
  REAL(KIND=JPRB) :: DELT_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: RATO_D (NJPLEV,KNPF)
  REAL(KIND=JPRB) :: DELTO_D(NJPLEV,KNPF)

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

  SUM1(:)        =0.
  SUM2(:)        =0.
  SUM3(:)        =0.
  SUM4(:)        =0.
  SUM5(:)        =0.
  SUM6(:)        =0.
  SUM7(:)        =0.
  SUM8(:)        =0.

  SUM2_D (:)     =0.
  SUM3_D (:)     =0.
  SUM4_D (:)     =0.
  SUM5_D (:)     =0.
  SUM6_D (:)     =0.
  SUM7_D (:)     =0.

  XXO (:,:,:)    =0.
  XXW (:,:,:)    =0.
  XXM (:,:,:)    =0.


  
  DO JL=1,JPLEV
     DO jk=1,knpf

       IF(JL ==1 )THEN

!---------Set up profile variables for mixed gases----------------------

          RATT(JL,JK)  = TEMP(JL,JK)/TREF(JL,KSAT)
          DPPRT        = 0.

!DJS      SUM1(JK)     = SUM1(JK)+DPPRT
          PWTR(JL,JK)  = SUM1(JK)

!---------Set up profile variables for water vapour---------------------

          DELT_D(JL,JK) =TEMP_D(JL,JK)-TREF  (JL,KSAT)
          RATW (JL,JK) = WMIX(JL,JK)/WREF (JL,KSAT)
          DELT (JL,JK) = TEMP(JL,JK)

          DPPWP_D=(DPP(JL)*WMIX_D(JL,JK))
          DPPWR_D=(DPP(JL)*WREF(JL,KSAT))

          DPPWP        = DPP(JL)*WMIX(JL,JK)
          DPPWR        = 0. 

          SUM2_D(JK)=SUM2_D(JK)+DPPWP_D
          SUM3_D(JK)=SUM3_D(JK)+DPPWR_D

          SUM2(JK)     = SUM2(JK)+DPPWP
!DJS      SUM3(JK)     = SUM3(JK)+DPPWR
          PWWR (JL,JK) = SUM2(JK)/SUM3_D(JK)-SUM2_D(JK)*SUM3(JK)/SUM3_D(JK)**2

!---------Set up profile variables for ozone----------------------------

          RATO_D (JL,JK) = OZON_D(JL,JK)/OZREF(JL,KSAT)
          DELTO_D(JL,JK) = TEMP_D(JL,JK)-TOZREF(JL,KSAT)

          RATO (JL,JK) = OZON(JL,JK)/OZREF(JL,KSAT)
          DELTO(JL,JK) = TEMP(JL,JK)
          RATTO(JL,JK) = TEMP(JL,JK)/TOZREF(JL,KSAT)


          DPPO_D=DPP(JL)*OZON_D(JL,JK)
          DPPOR_D=DPP(JL)*OZREF(JL,KSAT)

          DPPO         = DPP(JL)*OZON(JL,JK)
          DPPOR        = 0. 

          OU_D=OZON_D(JL,JK)
          OUR_D=OZREF(JL,KSAT)

          OU           = OZON(JL,JK)
          OUR          = 0. 
          DPPRORT      = 0.

          SUM4_D(JK)=SUM4_D(JK)+OU_D
          SUM5_D(JK)=SUM5_D(JK)+OUR_D

          SUM4(JK)     = SUM4(JK)+OU
!DJS      SUM5(JK)     = SUM5(JK)+OUR
          PUWOR(JL,JK) = SUM4(JK)/SUM5_D(JK)-SUM4_D(JK)*SUM5(JK)/SUM5_D(JK)**2

          SUM6_D(JK)=SUM6_D(JK)+DPPO_D
          SUM7_D(JK)=SUM7_D(JK)+DPPOR_D

          SUM6(JK)     = SUM6(JK)+DPPO
!DJS      SUM7(JK)     = SUM7(JK)+DPPOR
          PWOR (JL,JK) = SUM6(JK)/SUM7_D(JK)-SUM6_D(JK)*SUM7(JK)/SUM7_D(JK)**2

!DJS      SUM8(JK)     = SUM8(JK)+DPPRORT
          PWORTR(JL,JK)= SUM8(JK)

        ELSE IF (JL > 1)THEN

!---------Set up profile variables for mixed gases----------------------

          RATT(JL,JK) =(TEMP(JL,JK)+TEMP(JL-1,JK))/(TREF(JL,KSAT)  +TREF(JL-1,KSAT))
          DPPRT   =DPP(JL)*RATT(JL-1,JK)

          SUM1(JK) = SUM1(JK)+DPPRT
          PWTR(JL,JK)  = SUM1(JK)
  


!---------Set up profile variables for water vapour---------------------

          DELT_D(JL,JK) =0.5*(TEMP_D(JL,JK)+TEMP_D(JL-1,JK)-TREF(JL,KSAT)-TREF  (JL-1,KSAT))
          RATW(JL,JK) =(WMIX(JL,JK)+WMIX(JL-1,JK))/(WREF(JL,KSAT)  +WREF(JL-1,KSAT))
          DELT(JL,JK) =0.5*(TEMP(JL,JK)+TEMP(JL-1,JK))



          DPPWP_D=DPP(JL)*0.5*(WMIX_D(JL,JK)+WMIX_D(JL-1,JK))
          DPPWR_D=DPP(JL)*0.5*(WREF(JL,KSAT)+WREF(JL-1,KSAT))

          DPPWP   =DPP(JL)*0.5*(WMIX(JL,JK)+WMIX(JL-1,JK))
          DPPWR   =0.

          SUM2_D(JK)=SUM2_D(JK)+DPPWP_D
          SUM3_D(JK)=SUM3_D(JK)+DPPWR_D

          SUM2(JK) = SUM2(JK)+DPPWP
!DJS      SUM3(JK) = SUM3(JK)+DPPWR

          PWWR (JL,JK) = SUM2(JK)/SUM3_D(JK)-SUM2_D(JK)*SUM3(JK)/SUM3_D(JK)**2

!---------Set up profile variables for ozone----------------------------

          RATO_D(JL,JK) =(OZON_D(JL,JK)+OZON_D(JL-1,JK))/(OZREF(JL,KSAT) +OZREF(JL-1,KSAT))
          DELTO_D(JL,JK)=0.5*(TEMP_D(JL,JK)+TEMP_D(JL-1,JK)-TOZREF(JL,KSAT)-TOZREF(JL-1,KSAT))

          RATO(JL,JK) =(OZON(JL,JK)+OZON(JL-1,JK))/(OZREF(JL,KSAT) +OZREF(JL-1,KSAT))
          DELTO(JL,JK)=0.5*(TEMP(JL,JK)+TEMP(JL-1,JK))
          RATTO(JL,JK)=(TEMP(JL,JK)+TEMP(JL-1,JK))/(TOZREF(JL,KSAT)+TOZREF(JL-1,KSAT))

          DPPO_D=DPP(JL)*0.5*(OZON_D(JL,JK)+OZON_D(JL-1,JK))
          DPPOR_D=DPP(JL)*0.5*(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))

          DPPO    =DPP(JL)*0.5*(OZON(JL,JK)+OZON(JL-1,JK))
          DPPOR   =0.

          OU_D=0.5*(OZON_D(JL,JK)+OZON_D(JL-1,JK))
          OUR_D=0.5*(OZREF(JL,KSAT)+OZREF(JL-1,KSAT))

          OU      =0.5*(OZON(JL,JK)+OZON(JL-1,JK))
          OUR     =0.
          DPPRORT =DPP(JL)*DELTO(JL-1,JK)*RATO_D(JL-1,JK)+DPP(JL)*DELTO_D(JL-1,JK)*RATO(JL-1,JK)

          SUM4_D(JK)=SUM4_D(JK)+OU_D
          SUM5_D(JK)=SUM5_D(JK)+OUR_D

          SUM4(JK) = SUM4(JK)+OU
!DJS      SUM5(JK) = SUM5(JK)+OUR
          PUWOR(JL,JK) = SUM4(JK)/SUM5_D(JK)-SUM4_D(JK)*SUM5(JK)/SUM5_D(JK)**2

          SUM6_D(JK)=SUM6_D(JK)+DPPO_D
          SUM7_D(JK)=SUM7_D(JK)+DPPOR_D

          SUM6(JK) = SUM6(JK)+DPPO
!DJS      SUM7(JK) = SUM7(JK)+DPPOR
          PWOR (JL,JK) = SUM6(JK)/SUM7_D(JK)-SUM6_D(JK)*SUM7(JK)/SUM7_D(JK)**2

          SUM8(JK) = SUM8(JK)+DPPRORT
          PWORTR(JL,JK)= SUM8(JK)

        ENDIF
     ENDDO
  ENDDO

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
!---------Set up profile variables for mixed gases----------------------
        ! variables for mixed gas transmittances

        XXM(JL,JK,1)  = 0.
        XXM(JL,JK,2)  = 0. 
        XXM(JL,JK,3)  = XPATH(JK)*RATT(JL,JK) 
        XXM(JL,JK,4)  = 2        *RATT(JL,JK)*XXM_D(JL,JK,3) 
        XXM(JL,JK,5)  = RATT(JL,JK) 
        XXM(JL,JK,6)  = 2        *RATT(JL,JK)*XXM_D(JL,JK,5) 
        XXM(JL,JK,7)  = XPATH(JK)*PWTR(JL,JK) 
        XXM(JL,JK,8)  = XPATH(JK)*PWTR(JL,JK)/XXM_D(JL,JK,5)-                            &
                        XXM_D(JL,JK,7)*RATT(JL,JK)/XXM_D(JL,JK,5)**2
        XXM(JL,JK,9)  = 0. 

        IF (JL == 1 ) THEN
          XXM(JL,JK,10) = 0.
        ELSE
          XXM(JL,JK,10) = XPATH(JK)**2*0.25*PWTR(JL,JK)/(XXM_D(JL,JK,10))**3
        ENDIF

        !                
        ! variables for water vapour transmittance
        XXW(JL,JK,1)  = XPATH(JK)*RATW(JL,JK) 

        XXW(JL,JK,2)  = 0.5*XPATH(JK)*RATW(JL,JK)/XXW_D(JL,JK,2)

        XXW(JL,JK,3)  = 2*XPATH(JK)*XXW_D(JL,JK,3)*RATW(JL,JK)/XXW_D(JL,JK,1)-          &
                        XPATH(JK)*XXW_D(JL,JK,3)**2*PWWR(JL,JK)/XXW_D(JL,JK,1)**2

        XXW(JL,JK,4)  = XXW_D(JL,JK,1)*DELT(JL,JK)+                                     &
                        XPATH(JK)*XXW_D(JL,JK,4)*RATW(JL,JK)/XXW_D(JL,JK,1) 

        XXW(JL,JK,5)  = 2*XPATH(JK)*XXW_D(JL,JK,1)*RATW(JL,JK) 

        XXW(JL,JK,6)  = XXW_D(JL,JK,2)*DELT(JL,JK)+                                     &
                        0.5*XPATH(JK)*XXW_D(JL,JK,6)*RATW(JL,JK)/XXW_D(JL,JK,1)                               

        XXW(JL,JK,7)  = XPATH(JK)*RATW(JL,JK)*0.25/XXW_D(JL,JK,7)**3 

        XXW(JL,JK,8)  = 1.5*XPATH(JK)*XXW_D(JL,JK,8)*RATW(JL,JK)/XXW_D(JL,JK,1)-        &
                        XPATH(JK)*XXW_D(JL,JK,8)*PWWR(JL,JK)/SQRT(XXW_D(JL,JK,13)) 

        XXW(JL,JK,9)  = 3*XXW_D(JL,JK,1)**2*XPATH(JK)*RATW(JL,JK)

        XXW(JL,JK,10)  =4*XPATH(JK)*XXW_D(JL,JK,9)*RATW(JL,JK)

!DJS      IF ( DELT_D(JL,JK) >= 0. ) THEN
!DJS        XXW(JL,JK,11)= XPATH(JK)*RATW(JL,JK)*DELT_D(JL,JK)*                          &
!DJS        DELT_D(JL,JK)+XXW_D(JL,JK,1)*2*DELT_D(JL,JK)*                               &
!DJS        DELT(JL,JK)                                              
!DJS      ELSE IF ( DELT_D(JL,JK) < 0. ) THEN
!DJS        XXW(JL,JK,11)= XPATH(JK)*RATW(JL,JK)*DELT_D(JL,JK)*                          &
!DJS        ABS(DELT_D(JL,JK))+XXW_D(JL,JK,1)*DELT(JL,JK)*                              &
!DJS        ABS(DELT_D(JL,JK))-XXW_D(JL,JK,1)*DELT_D(JL,JK)*DELT(JL,JK)
!DJS      END IF

            XXW(JL,JK,11)= XPATH(JK)*RATW(JL,JK)*DELT_D(JL,JK)*                          &
            ABS(DELT_D(JL,JK))+2.0*XXW_D(JL,JK,1)*DELT(JL,JK)*ABS(DELT_D(JL,JK))


        XXW(JL,JK,12)  = 4*XPATH(JK)*XXW_D(JL,JK,12)*PWWR(JL,JK)/SQRT(XXW_D(JL,JK,13)) 

        XXW(JL,JK,13)  =2*XPATH(JK)*SQRT(XXW_D(JL,JK,13))*PWWR(JL,JK) 

        XXW(JL,JK,14)  =2*XPATH(JK)*XXW_D(JL,JK,14)*RATW(JL,JK)/XXW_D(JL,JK,1)-          &
                        XPATH(JK)*XXW_D(JL,JK,14)**2*RATT(JL,JK)/XXW_D(JL,JK,1)**2 

        XXW(JL,JK,15)  =2*XPATH(JK)*XXW_D(JL,JK,15)*RATW(JL,JK)/XXW_D(JL,JK,1)-    &
                        4*XPATH(JK)*XXW_D(JL,JK,15)*RATT(JL,JK)*XXW_D(JL,JK,14)/XXW_D(JL,JK,1)**2

        
        ! variables for ozone transmittances
        XXO(JL,JK,1)  = XPATH(JK)*RATO(JL,JK)

        XXO(JL,JK,2)  = 0.5*XPATH(JK)*RATO(JL,JK)/XXO_D(JL,JK,2) 

        XXO(JL,JK,3)  = XPATH(JK)*XXO_D(JL,JK,3)*RATO(JL,JK)/XXO_D(JL,JK,1) +           &
                        XXO_D(JL,JK,1)*DELTO(JL,JK) 

        XXO(JL,JK,4)  = 2*XPATH(JK)*XXO_D(JL,JK,1)*RATO(JL,JK) 

        XXO(JL,JK,5)  = XXO_D(JL,JK,2)*DELTO(JL,JK)+                                    &
                        0.5*XPATH(JK)*XXO_D(JL,JK,3)*RATO(JL,JK)/(XXO_D(JL,JK,2)**3) 

        XXO(JL,JK,6)  = XXO_D(JL,JK,1)**2*PWOR(JL,JK)/XPATH(JK)+                        &
                        2*XXO_D(JL,JK,1)*XXO_D(JL,JK,10)*RATO(JL,JK)/XPATH(JK)

        XXO(JL,JK,7)  = 1.5*XPATH(JK)*XXO_D(JL,JK,2)*RATO(JL,JK)/XXO_D(JL,JK,10)-       &
                        XPATH(JK)*XXO_D(JL,JK,2)**3*PWOR(JL,JK)/XXO_D(JL,JK,10)**2

        XXO(JL,JK,8)  = XPATH(JK)*XXO_D(JL,JK,8)*RATO(JL,JK)/XXO_D(JL,JK,1) +           &
                        XPATH(JK)*XXO_D(JL,JK,8)*PWOR(JL,JK)/XXO_D(JL,JK,10)-           & 
                        XPATH(JK)*XXO_D(JL,JK,8)**2*PUWOR(JL,JK)/(XXO_D(JL,JK,1)*XXO_D(JL,JK,10)) 

        XXO(JL,Jk,9)  = XPATH(JK)*SQRT(XXO_D(JL,JK,10))*RATO(JL,JK) +                   &
                        0.5*XPATH(JK)*XXO_D(JL,JK,1)*PWOR(JL,JK)/SQRT(XXO_D(JL,JK,10))

        XXO(JL,JK,10) = XPATH(JK)*PWOR(JL,JK)

        XXO(JL,JK,11) = 2*XPATH(JK)*XXO_D(JL,JK,10)*PWOR(JL,JK)

        !
        ! ------------- variables for cloud liquid water transmittance
        xxc(jl,jk,1)=zdc(jl)*cldw(jl,jk)*xpath(jk)
        !
        ! average cloud absorption over layer here.
        IF (jl > 1)THEN
           xxc(jl,jk,1)=0.5*(xxc(jl,jk,1) + zdc(jl)*cldw(jl-1,jk)*xpath(jk))
        ENDIF
   
     ENDDO
  ENDDO
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRFTAUTL
