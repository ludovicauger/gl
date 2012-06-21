      SUBROUTINE CPTAVE(PTHESAT,PTHECAP,PTHEPWP,PCKSAT,PSISAT,PB,KPAR)

!     COMPUTES AVERAGE SOIL PROPERTIES FOR THREE BROAD CLASSES OF SOIL

!           COARSE
!           MEDIUM
!           FINE

!     THE PROPERTIES TO BE DERIVED FOR EACH OF THE THREE SOIL TYPES ARE:

!           SOIL WETNESS AT SATURATION                  (PTHESAT)
!           SOIL WETNESS AT FIELD CAPACITY              (PTHECAP)
!           SOIL WETNESS AT PERMANENT WILTING POINT     (PTHEPWP)
!           CONDUCTIVITY AT SATURATION                  (PCKSAT)
!           SOIL WATER POTENTIAL AT SATURATION          (PSISAT)
!           B EXPONENT FOR CH FORMULA                   (PB)



!     ASSUMPTIONS:

!        1) CLAPP AND HORNBERGER (1978, CH) TYPE OF DEPENDENCY OF PSI AND
!           K ON SOIL WETNESS
!        2) SATURATION SOIL WETNESSES (POROSITY) FROM CH
!        3) PWP AND CAP SOIL WETNESSES FROM PATTERSON (1990, PAT)



!     METHOD:

!        1) GET ZWSAT FROM CH, ZWCAP AND ZWPWP FROM PAT FOR THE 11
!           USDA TEXTURAL CLASSES
!        2) AVERAGE (1) VALUES FOR EACH OF THE 3 CLASSES
!              COARSE        1,2,3,6
!              MEDIUM        4,5,7,8
!              FINE          9,10,11
!        3) GET ZKSAT FROM CH FOR EACH OF THE TEXTURAL CLASSES
!        4) AVERAGE (3) FOR THE CLASSES DEFINED IN (2)
!        5) DETERMINE PSISAT, B FOR EACH OF THE 3 CLASSES BY SOLVING
!           SIMULTANEOUSLY
!              PSI(PTHEPWP)=-15 BAR
!              PSI(PTHECAP)=-0.33 BAR



      PARAMETER (JPSOILTY=11,JPTEXT=3)

!     CONSTANTS FOR DEFINING THE SOIL WATER HOLDING CHARACTERISTICS

!     THE FOLLOWING ARE FUNCTION OF SOIL TYPE

!        ZWSAT - CLAPP AND HORNBERGER, 1978
!        ZWCAP, ZWPWP - PATTERSON, 1990

!           (NOTE REVERSAL OF POSTION 4 AND 5 IN PATTERSON TABLES)

      REAL , DIMENSION(JPSOILTY) :: ZWSAT=(/ 
     &            0.395, 0.410, 0.435, 0.485, 0.451,
     &            0.420, 0.477, 0.476, 0.426, 0.492,
     &            0.482/)
      REAL , DIMENSION(JPSOILTY) :: ZWCAP=(/ 
     &            0.093, 0.172, 0.229, 0.341, 0.288,
     &            0.280, 0.345, 0.317, 0.311, 0.338,
     &            0.384/)
      REAL , DIMENSION(JPSOILTY) :: ZWPWP=(/ 
     &            0.033, 0.058, 0.100, 0.153, 0.145,
     &            0.157, 0.201, 0.187, 0.188, 0.207,
     &            0.250/)

!     CONSTANTS FOR HYDRAULIC DIFFUSIVITY AND HYDRAULIC CONDUCTIVITY

!     THE FOLLOWING ARE FUNCTION OF SOIL TYPE (CLAPP AND HORNBERGER)

      REAL , DIMENSION(JPSOILTY) :: ZWCONS=(/ 
     &            176.E-6, 156.E-6, 34.7E-6, 7.20E-6, 6.95E-6,
     &            6.30E-6, 1.70E-6, 2.45E-6, 2.16E-6, 1.03E-6,
     &            1.28E-6/)
      REAL ZPSIPWP(JPTEXT),ZPSICAP(JPTEXT)

      REAL PTHESAT(KPAR),PTHECAP(KPAR),PTHEPWP(KPAR),PCKSAT(KPAR)
      REAL PSISAT(KPAR),PB(KPAR)


!     THE FOLLOWING ARE THE USDA SOIL TYPES

!     SOIL TYPE 1 (SAND)
!     SOIL TYPE 2 (LOAMY SAND)
!     SOIL TYPE 3 (SANDY LOAM)
!     SOIL TYPE 4 (SILT LOAM)
!     SOIL TYPE 5 (LOAM)
!     SOIL TYPE 6 (SANDY CLAY LOAM)
!     SOIL TYPE 7 (SILTY CLAY LOAM)
!     SOIL TYPE 8 (CLAY LOAM)
!     SOIL TYPE 9 (SANDY CLAY)
!     SOIL TYPE 10 (SILTY CLAY)
!     SOIL TYPE 11 (CLAY)

!     -----------------------------------------------------------------

!*       1.  COMPUTE PTHESAT,PTHECAP,PTHEPWP.
!            --------------------------------

      CALL AVECLA(ZWSAT,PTHESAT)
      CALL AVECLA(ZWCAP,PTHECAP)
      CALL AVECLA(ZWPWP,PTHEPWP)

!     -----------------------------------------------------------------

!*      2.   COMPUTE KSAT.
!            -------------

      CALL AVECLA(ZWCONS,PCKSAT)

!     -----------------------------------------------------------------

!*      3.   COMPUTE PSISAT, PB.
!            -------------------

      ZFAC=1000.*100./(1000.*9.8)
      ZPSIPWP(1)=-15.*ZFAC
      ZPSIPWP(2)=-15.*ZFAC
      ZPSIPWP(3)=-15.*ZFAC
      ZPSICAP(1)=-0.33*ZFAC
      ZPSICAP(2)=-0.33*ZFAC
      ZPSICAP(3)=-0.33*ZFAC
      DO J=1,JPTEXT
        PB(J)=LOG(ZPSICAP(J)/ZPSIPWP(J))/LOG(PTHEPWP(J)/PTHECAP(J))
        PSISAT(J)=ZPSICAP(J)/((PTHESAT(J)/PTHECAP(J))**PB(J))
      ENDDO

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE CPTAVE


