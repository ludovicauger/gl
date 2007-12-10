SUBROUTINE pseudo_sat(NLEV,NLON,NLAT,         &
                      CI,CW,SNOW,Q,T,PS,T0M,  &
                      COAST,FSTOR2,           &
	              AH,BH,AF,BF,PARAMKEY)
 
 
 ! Compute cloud properties used for pseudo satellite images 
 ! 
 ! 
 ! Lisa Bengtsson 2007-05-22 
 ! Karl-Ivar Ivarsson 2007-10 Add surface temp
 ! Lisa Bengtsson 2007-12 Add snow

  IMPLICIT NONE

! Input
  INTEGER, INTENT(IN ) :: NLEV,NLON,NLAT,PARAMKEY
  REAL,    INTENT(IN ) :: CW(NLON*NLAT,NLEV), T0M(NLON*NLAT), &
                          CI(NLON*NLAT,NLEV), SNOW(NLON*NLAT,NLEV), &
                          COAST(NLON*NLAT), &
                          T(NLON*NLAT,NLEV), AH(NLEV+1), &
                          BH(NLEV+1), AF(NLEV), BF(NLEV), &
                          PS(NLON*NLAT), Q(NLON*NLAT,NLEV)

! Output
  REAL,     INTENT(OUT ) :: FSTOR2(NLON*NLAT)

! Local
  INTEGER :: JHOR, KHOR, JK
  REAL :: ZDP, PRETAH(NLON*NLAT,NLEV+1), PRETAF(NLON*NLAT,NLEV+1) 
!-----------------------------------------------------------------------
! Parameters for the pseudo satellite images
!
      REAL ZIRCST,ZWVCST,ZVSCST,NEWCW(NLON*NLAT,NLEV)
      REAL ZSATVAR
      INTEGER COUNTER
!
!

! Constants for pseudo satellite images
!
      DATA ZIRCST,ZWVCST,ZVSCST/0.5,3.,1./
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
! 131 105 0 = cloud top temperature (infrared)
! 132 105 0 = water vapour brightness temperature
! 133 105 0 = water vapour br. temp. + correction for clouds
! 134 105 0 = cloud water reflectivity (visible)
!
! See Tijm Hirlam newsletter 46 for the recipe that is used in the
! calculation of the pseudo satellite images
!
          IF( PARAMKEY.EQ.131) THEN
!*         8.1.4.22a Cloud top temperature image (radiation
!                    temperature of clouds)
!
            DO JHOR=1,KHOR
               FSTOR2(JHOR) = T0M(JHOR) ! - 100*COAST(JHOR)*(1.-COAST(JHOR))
            END DO

            DO JK=NLEV,1,-1
            DO JHOR=1,KHOR
                 ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
                 FSTOR2(JHOR) = FSTOR2(JHOR)* &
                 (1.-(min(1.,(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                 ZDP/ZIRCST)))+ &
                 T(JHOR,JK)*(min(1.,(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                 ZDP/ZIRCST))
            END DO
            END DO

          ELSE IF( PARAMKEY.EQ.132) THEN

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
                 ZSATVAR=0.85*((100000./PRETAF(JHOR,JK))**(0.9834))* &
                   ((300./T(JHOR,JK))**2.5294)
                 ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
                 FSTOR2(JHOR) = FSTOR2(JHOR) * &
                 (1.-(min(1.,Q(JHOR,JK) * &
                 ZDP/ZSATVAR)))+ &
                 T(JHOR,JK)*(min(1.,Q(JHOR,JK) * &
                 ZDP/ZSATVAR))
            END DO
            END DO

          ELSE IF( PARAMKEY.EQ.133) THEN
         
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
               ZSATVAR=0.85*((100000./PRETAF(JHOR,JK))**(0.9834))* &
                    ((300./T(JHOR,JK))**2.5294)
               ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
               FSTOR2(JHOR) = &
                FSTOR2(JHOR) *(1.-(min(1.,Q(JHOR,JK) * &
                ZDP/ZSATVAR+3.*(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                ZDP/ZIRCST)))+ &
                T(JHOR,JK)*(min(1.,Q(JHOR,JK) * &
                ZDP/ZSATVAR+3.*(CW(JHOR,JK)+CI(JHOR,JK)+SNOW(JHOR,JK))* &
                ZDP/ZIRCST))
            END DO
            END DO
       
          ELSE IF( PARAMKEY.EQ.134) THEN
      
!*         8.1.4.22c Visible (reflectivity) image
!                    (reflectivity of cloud water)
!           
            DO JHOR=1,KHOR
                FSTOR2(JHOR) = COAST(JHOR)*0.1 ! + COAST(JHOR)*(1.-COAST(JHOR)) ! (0.7 orig)
!                FSTOR2(JHOR) = 10.*COAST(JHOR)*(1.-COAST(JHOR))
            END DO

            DO JK=NLEV,1,-1
            DO JHOR=1,KHOR
              ZSATVAR = 0.5
! camtest              IF (T(JHOR,JK).LT.237.16) THEN
              IF (T(JHOR,JK).LT.233.16) THEN
! oper 635              IF (T(JHOR,JK).LT.233.16) THEN
                ZSATVAR=2.*ZVSCST
              ENDIF

!       orig gl:
!              IF (T(JHOR,JK).GE.250.AND.T(JHOR,JK).LT.273.16) THEN
!                ZSATVAR=0.5*ZVSCST+1.5*(273.16-T(JHOR,JK))/(23.16)
!              ENDIF
!        currently transitition from -4 to -36
!cam3 test              IF (T(JHOR,JK).GE.237.16.AND.T(JHOR,JK).LT.269.16) THEN
!cam3 test                ZSATVAR=0.5*ZVSCST+1.5*(269.16-T(JHOR,JK))/32.
              IF (T(JHOR,JK).GE.233.16.AND.T(JHOR,JK).LT.273.16) THEN
                ZSATVAR=0.5*ZVSCST+1.5*(273.16-T(JHOR,JK))/40.
! oper 635             IF (T(JHOR,JK).GE.233.16.AND.T(JHOR,JK).LT.273.16) THEN
! oper 635                ZSATVAR=0.5*ZVSCST+1.5*(273.16-T(JHOR,JK))/40.
              ENDIF
!              ZSATVAR=ZSATVAR*5.
!             CAM3 orig :
!              IF (T(JHOR,JK).GE.233.16.AND.T(JHOR,JK).LT.263.16) THEN
!                ZSATVAR=0.5*ZVSCST+1.5*(263.16-T(JHOR,JK))/30.
!              ENDIF

              ZDP=(PRETAH(JHOR,JK+1)-PRETAH(JHOR,JK))
              FSTOR2(JHOR) = FSTOR2(JHOR) + (CW(JHOR,JK)+ & 
                 CI(JHOR,JK)+SNOW(JHOR,JK))*ZDP*ZSATVAR
              IF (JK.EQ.1) THEN
                ZDP=0.-FSTOR2(JHOR)
                FSTOR2(JHOR)=1.-2.7**(ZDP)
                FSTOR2(JHOR)=MIN(1.,FSTOR2(JHOR))
              ENDIF
!               IF (JHOR.EQ.KHOR) THEN
!                  write(*,*)'SAT ',JK,CW(JHOR,JK),COAST(JHOR),T(JHOR,JK),ZDP,ZSATVAR,FSTOR2(JHOR)
!               ENDIF
            END DO
            END DO
          
          END IF

END SUBROUTINE pseudo_sat
