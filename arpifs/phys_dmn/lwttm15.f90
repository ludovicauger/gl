      SUBROUTINE LWTTM15(KIDIA,KFDIA,KLON, PGA,PGB,PUU1,PUU2, PTT)

!**** *LWTT15* - LONGWAVE TRANSMISSION FUNCTIONS
!****            FROZEN VERSION (CYCLE 15) OF LWTT

!     PURPOSE.
!     --------
!           THIS ROUTINE COMPUTES THE TRANSMISSION FUNCTIONS FOR ALL THE
!     ABSORBERS (H2O, UNIFORMLY MIXED GASES, AND O3) IN ALL SIX SPECTRAL
!     INTERVALS.

!**   INTERFACE.
!     ----------
!          *LWTT15* IS CALLED FROM *LWVN15*, *LWVD15*, *LWVB15*


!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PGA, PGB                     ; PADE APPROXIMANTS
! PUU1   : (KLON,NUA15)         ; ABSORBER AMOUNTS FROM TOP TO LEVEL 1
! PUU2   : (KLON,NUA15)         ; ABSORBER AMOUNTS FROM TOP TO LEVEL 2  
!     ==== OUTPUTS ===
! PTT    : (KLON,NTRA15)        ; TRANSMISSION FUNCTIONS

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. TRANSMISSION FUNCTION BY H2O AND UNIFORMLY MIXED GASES ARE
!     COMPUTED USING PADE APPROXIMANTS AND HORNER'S ALGORITHM.
!          2. TRANSMISSION BY O3 IS EVALUATED WITH MALKMUS'S BAND MODEL.
!          3. TRANSMISSION BY H2O CONTINUUM AND AEROSOLS FOLLOW AN
!     A SIMPLE EXPONENTIAL DECREASE WITH ABSORBER AMOUNT.

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 88-12-15 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

      USE YOMLW15  , ONLY : NTRA15   ,NUA15    ,O1H15    ,O2H15    ,
     &            RPIALF015

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*        0.1   ARGUMENTS
!               ---------

      REAL PUU1(KLON,NUA15), PUU2(KLON,NUA15), PTT(KLON,NTRA15)
     &  ,  PGA(KLON,8,2), PGB(KLON,8,2)

!     ------------------------------------------------------------------
!DIR$ VFUNCTION SQRTHF


!*         1.     HORNER'S ALGORITHM FOR H2O AND CO2 TRANSMISSION
!                 -----------------------------------------------



      DO JA = 1 , 8
        DO JL = KIDIA,KFDIA
          ZZ      =SQRT(PUU1(JL,JA) - PUU2(JL,JA))
          ZXD      =PGB( JL,JA,1) + ZZ       *(PGB( JL,JA,2) + 
     &     ZZ       )
          ZXN      =PGA( JL,JA,1) + ZZ       *(PGA( JL,JA,2) )
          PTT(JL,JA)=ZXN      /ZXD
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         2.     CONTINUUM, OZONE AND AEROSOL TRANSMISSION FUNCTIONS
!                 ---------------------------------------------------


      DO JL = KIDIA,KFDIA
        PTT(JL, 9) = PTT(JL, 8)

!-  CONTINUUM ABSORPTION: E- AND P-TYPE

        ZPU   = 0.002 * (PUU1(JL,10) - PUU2(JL,10))
        ZPU10 = 112. * ZPU
        ZPU11 = 6.25 * ZPU
        ZPU12 = 5.00 * ZPU
        ZPU13 = 80.0 * ZPU
        ZEU   = (PUU1(JL,11) - PUU2(JL,11))
        ZEU10 =  12. * ZEU
        ZEU11 = 6.25 * ZEU
        ZEU12 = 5.00 * ZEU
        ZEU13 = 80.0 * ZEU

!-  OZONE ABSORPTION

        ZX = (PUU1(JL,12) - PUU2(JL,12))
        ZY = (PUU1(JL,13) - PUU2(JL,13))
        ZUXY = 4. * ZX * ZX / (RPIALF015 * ZY)
        ZSQ1 = SQRT(1. + O1H15 * ZUXY ) - 1.
        ZSQ2 = SQRT(1. + O2H15 * ZUXY ) - 1.
        ZVXY = RPIALF015 * ZY / (2. * ZX)
        ZAERCN = (PUU1(JL,17) -PUU2(JL,17)) + ZEU12 + ZPU12
        ZTO1 = EXP( - ZVXY * ZSQ1 - ZAERCN )
        ZTO2 = EXP( - ZVXY * ZSQ2 - ZAERCN )

!-- TRACE GASES (CH4, N2O, CFC-11, CFC-12)

!* CH4 IN INTERVAL 800-970 + 1110-1250 CM-1

        ZXCH4 = (PUU1(JL,19) - PUU2(JL,19))
        ZYCH4 = (PUU1(JL,20) - PUU2(JL,20))
        ZUXY = 4. * ZXCH4*ZXCH4/(0.103*ZYCH4)
        ZSQH41 = SQRT(1. + 33.7 * ZUXY) - 1.
        ZVXY = 0.103 * ZYCH4 / (2. * ZXCH4)
        ZODH41 = ZVXY * ZSQH41

!* N2O IN INTERVAL 800-970 + 1110-1250 CM-1

        ZXN2O = (PUU1(JL,21) - PUU2(JL,21))
        ZYN2O = (PUU1(JL,22) - PUU2(JL,22))
        ZUXY = 4. * ZXN2O*ZXN2O/(0.416*ZYN2O)
        ZSQN21 = SQRT(1. + 21.3 * ZUXY) - 1.
        ZVXY = 0.416 * ZYN2O / (2. * ZXN2O)
        ZODN21 = ZVXY * ZSQN21

!* CH4 IN INTERVAL 1250-1450 + 1880-2820 CM-1

        ZUXY = 4. * ZXCH4*ZXCH4/(0.113*ZYCH4)
        ZSQH42 = SQRT(1. + 400. * ZUXY) - 1.
        ZVXY = 0.113 * ZYCH4 / (2. * ZXCH4)
        ZODH42 = ZVXY * ZSQH42

!* N2O IN INTERVAL 1250-1450 + 1880-2820 CM-1

        ZUXY = 4. * ZXN2O*ZXN2O/(0.197*ZYN2O)
        ZSQN22 = SQRT(1. + 2000. * ZUXY) - 1.
        ZVXY = 0.197 * ZYN2O / (2. * ZXN2O)
        ZODN22 = ZVXY * ZSQN22

!* CFC-11 IN INTERVAL 800-970 + 1110-1250 CM-1

        ZA11 = (PUU1(JL,23) - PUU2(JL,23)) * 4.404E+05
        ZTTF11 = 1. - ZA11 * 0.003225

!* CFC-12 IN INTERVAL 800-970 + 1110-1250 CM-1

        ZA12 = (PUU1(JL,24) - PUU2(JL,24)) * 6.7435E+05
        ZTTF12 = 1. - ZA12 * 0.003225

        ZUU11 = - (PUU1(JL,15) - PUU2(JL,15)) - ZEU10 - ZPU10
        ZUU12 = - (PUU1(JL,16) - PUU2(JL,16)) - ZEU11 - ZPU11 -
     &   ZODH41 - ZODN21
        PTT(JL,10) = EXP( - (PUU1(JL,14)- PUU2(JL,14)) )
        PTT(JL,11) = EXP( ZUU11 )
        PTT(JL,12) = EXP( ZUU12 ) * ZTTF11 * ZTTF12
        PTT(JL,13) = 0.7554 * ZTO1 + 0.2446 * ZTO2
        PTT(JL,14) = PTT(JL,10) * EXP( - ZEU13 - ZPU13 )
        PTT(JL,15) = EXP ( - (PUU1(JL,14) - PUU2(JL,14)) - ZODH42-
     &   ZODN22 )
      ENDDO

      RETURN
      END SUBROUTINE LWTTM15
