SUBROUTINE pseudo_sat(LCI,NLEV,NLON,NLAT,        &
                      CI,CW,SNOW,Q,T,PS,T0M,     &
                      COAST,FSTOR2,              &
                      AH,BH,AF,BF,SHORTNAME)
 
 
 ! Compute cloud properties use glkind, only: jpim,jprb
 ! Compute cloud properties used for pseudo satellite images 
 !
 ! 
 ! Lisa Bengtsson 2007-05-22 
 !

  USE glkind, ONLY: jpim,jprb

  IMPLICIT NONE

! Input
  LOGICAL, INTENT(IN ) :: LCI
  INTEGER(KIND=jpim), INTENT(IN ) :: NLEV,NLON,NLAT
  REAL(KIND=jprb),    INTENT(IN ) :: CW(NLON*NLAT,NLEV), T0M(NLON*NLAT), &
                          CI(NLON*NLAT,NLEV), SNOW(NLON*NLAT,NLEV), &
                          COAST(NLON*NLAT), &
                          T(NLON*NLAT,NLEV), AH(NLEV+1), &
                          BH(NLEV+1), AF(NLEV), BF(NLEV), &
                          PS(NLON*NLAT), Q(NLON*NLAT,NLEV)

 CHARACTER(LEN=*), INTENT(IN) :: SHORTNAME

! Output
  REAL(KIND=jprb),     INTENT(OUT ) :: FSTOR2(NLON*NLAT)

! Local
  INTEGER(KIND=jpim) :: JHOR, KHOR, JK
  REAL(KIND=jprb) :: ZDP, PRETAH(NLON*NLAT,NLEV+1), PRETAF(NLON*NLAT,NLEV+1) 
!-----------------------------------------------------------------------
! Parameters for the pseudo satellite images
!
      REAL(KIND=jprb) ZIRCST,ZWVCST,ZVSCST,ZFICE
      REAL(KIND=jprb) ZSATVAR
!
!

! Constants for pseudo satellite images
!
      DATA ZIRCST,ZWVCST,ZVSCST/0.5_jprb,3._jprb,1._jprb/
!
!----------------------------------------------------------------------

!
!* DEFINE MODEL FULL LEVELS AND MODEL HALF LEVELS
!
!*        PRESSURES PRETAH & PRETAF
!

!     WRITE(*,*) 'from the beginning T0M=', T0M
      KHOR=NLON*NLAT
      DO JK=1,NLEV+1
         DO JHOR=1,KHOR
         IF (JK.LE.NLEV) THEN
            PRETAF(JHOR,JK) = AF(JK) + PS(JHOR)*BF(JK)
         ENDIF
         PRETAH(JHOR,JK) = AH(JK) + PS(JHOR)*BH(JK)
      END DO
      END DO 
!
!-----------------------------------------------------------------------

! pseudo satellite images
!=========================
! psct  'heightAboveGround' 0 = cloud top temperature (infrared)
! pstb  'heightAboveGround' 0 = water vapour brightness temperature
! pstbc 'heightAboveGround' 0 = water vapour br. temp. + correction for clouds
! pswc  'heightAboveGround' 0 = cloud water reflectivity (visible)
!
! See Hirlam newsletter 46 for the recipe that is used in the
! calculation of the pseudo satellite images
!
          IF( SHORTNAME .EQ. 'psct') THEN
!*         8.1.4.22a Cloud top temperature image (radiation
!                    temperature of clouds)
!
            DO JHOR=1,KHOR
               FSTOR2(JHOR) = T0M(JHOR)  
            END DO

            DO JK=NLEV,1,-1
            DO JHOR=1,KHOR
                 ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
                 FSTOR2(JHOR) = FSTOR2(JHOR)* &
                 (1._jprb-(min(1.0_jprb,(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                 ZDP/ZIRCST)))+ &
                 T(JHOR,JK)*(min(1.0_jprb,(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                 ZDP/ZIRCST))
               FSTOR2(JHOR) = FSTOR2(JHOR) + 3*(COAST(JHOR)*(1._jprb-COAST(JHOR)))**2
            END DO
            END DO
          ELSE IF( SHORTNAME .EQ. 'pstb') THEN

!          8.1.4.22b Water vapour image (radiation temperature
!                   of water vapour) with temperature and
!                    pressure dependent absorption and
!                    emission coefficient (ZSATVAR)
!
            DO JHOR=1,KHOR
               FSTOR2(JHOR) = T0M(JHOR)
            END DO

            DO JK=NLEV,1,-1
            DO JHOR=1,KHOR
                 ZSATVAR=0.85_jprb*((100000._jprb/PRETAF(JHOR,JK))**(0.9834_jprb))* &
                   ((300._jprb/T(JHOR,JK))**2.5294_jprb)
                 ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
                 FSTOR2(JHOR) = FSTOR2(JHOR) * &
                 (1._jprb-(min(1.0_jprb,Q(JHOR,JK) * &
                 ZDP/ZSATVAR)))+ &
                 T(JHOR,JK)*(min(1.0_jprb,Q(JHOR,JK) * &
                 ZDP/ZSATVAR))
            END DO
            END DO

          ELSE IF( SHORTNAME .EQ. 'pstbc' ) THEN
         
!*         8.1.4.22b Water vapour image (radiation temperature
!                    of water vapour) with temperature and
!                    pressure dependent absorption and
!                    emission coefficient (ZSATVAR) with
!                    correction for impact of clouds
!
            DO JHOR=1,KHOR
               FSTOR2(JHOR) = T0M(JHOR)
            END DO

            DO JK=NLEV,1,-1
            DO JHOR=1,KHOR
               ZSATVAR=0.85_jprb*((100000._jprb/PRETAF(JHOR,JK))**(0.9834_jprb))* &
                    ((300._jprb/T(JHOR,JK))**2.5294_jprb)
               ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
               FSTOR2(JHOR) = &
                FSTOR2(JHOR) *(1._jprb-(min(1.0_jprb,Q(JHOR,JK) * &
                ZDP/ZSATVAR+3._jprb*(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                ZDP/ZIRCST)))+ &
                T(JHOR,JK)*(min(1.0_jprb,Q(JHOR,JK) * &
                ZDP/ZSATVAR+3._jprb*(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                ZDP/ZIRCST))
            END DO
            END DO
       
          ELSE IF( SHORTNAME .EQ. 'pscw') THEN
      
!*         8.1.4.22c Visible (reflectivity) image
!                    (reflectivity of cloud water)
!           
            DO JHOR=1,KHOR
                FSTOR2(JHOR) = COAST(JHOR)*0.1_jprb ! + 3*(COAST(JHOR)*(1._jprb-COAST(JHOR)))**2 ! (0.7_jprb orig)
!                FSTOR2(JHOR) = 10.*COAST(JHOR)*(1.-COAST(JHOR))
            END DO

            DO JK=NLEV,1,-1
            DO JHOR=1,KHOR


              ZSATVAR = 0.5_jprb
! camtest              IF (T(JHOR,JK).LT.237.16) THEN
              IF(LCI)THEN
                 ZFICE=0._jprb
                 IF(CW(JHOR,JK)+CI(JHOR,JK) .GT. 0)THEN
                    ZFICE=MAX(0.0_jprb,MIN(1._jprb,CI(JHOR,JK)/(  CW(JHOR,JK)+CI(JHOR,JK)) ))
                 ENDIF
                 ZSATVAR=0.5_jprb*ZVSCST+1.5_jprb*ZFICE

              ELSE

                 IF (T(JHOR,JK) .LT. 233.16_jprb) THEN
                    ZSATVAR=2._jprb*ZVSCST
                 ENDIF

!        currently transitition from -4 to -36
!cam3 test              IF (T(JHOR,JK).GE.237.16.AND.T(JHOR,JK).LT.269.16) THEN
!cam3 test                ZSATVAR=0.5*ZVSCST+1.5*(269.16-T(JHOR,JK))/32.
                 IF (T(JHOR,JK) .GE. 233.16_jprb.AND.T(JHOR,JK) .LT. 273.16_jprb) THEN
                    ZSATVAR=0.5_jprb*ZVSCST+1.5_jprb*(273.16_jprb-T(JHOR,JK))/40._jprb

                 ENDIF
              ENDIF

              ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
              FSTOR2(JHOR) = FSTOR2(JHOR) + (CW(JHOR,JK)+ & 
                 CI(JHOR,JK))*ZDP*ZSATVAR
              IF (JK .EQ. 1) THEN
                ZDP=0._jprb-FSTOR2(JHOR)
                FSTOR2(JHOR)=1._jprb-2.7_jprb**(ZDP)
                FSTOR2(JHOR)=MIN(1.0_jprb,FSTOR2(JHOR))
              ENDIF
!               IF (JHOR.EQ.KHOR) THEN
!                  write(*,*)'SAT ',JK,CW(JHOR,JK),COAST(JHOR),T(JHOR,JK),ZDP,ZSATVAR,FSTOR2(JHOR)
!               ENDIF
            END DO
            END DO
          
          END IF

END SUBROUTINE pseudo_sat
