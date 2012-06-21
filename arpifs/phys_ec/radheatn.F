#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE RADHEATN
     &  (  KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV , LDZERO
     &  ,  PALB   , PAPHM1 , PAPM1  , PCLC
     &  ,  PDP    , PEMIS  , PEMTED , PEMTEU , PMU0
     &  ,  PQIWP  , PQLWP  , PQM1   
     &  ,  PTE    , PTM1   , PTRSOL , PTRSOD , PTSM1M ,PTSPHY
     &  ,  PHRSW  , PHRLW  
     &  ,  PFRSO  , PFRTH  , PFRSOD , PFRTHD )

!**** *RADHEAT* - COMPUTES TEMPERATURE CHANGES DUE TO RADIATION.

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE TENDENCIES OF THE ATMOSPHERE'S
!     TEMPERATURE DUE TO THE EFFECTS OF LONG WAVE AND SHORT WAVE
!     RADIATION. THE COMPUTATION IS DONE ON THE T-1 TIME LEVEL USING
!     VALUES OF ATMOSPHERIC TRANSMISIVITIES AND EMISSIVITIES THAT HAVE
!     BEEN STORED AT THE LAST FULL RADIATION TIME STEP. THE SURFACE
!     SOLAR FLUX LATER TO BE USED IN THE SOIL PROCESS CALCULATIONS IS
!     ALSO STORED.

!**   INTERFACE.
!     ----------

!          *RADHEAT* IS CALLED FROM *CALLPAR*.
!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE: TS,
!     T AND Q AT T-1 AND P ON LEVEL BOUNDARIES AND IN THE MIDDLE OF THE
!     LAYERS AT THE SAME TIME. ALSO USED ARE THE FOUR PARAMERTERS
!     DESCRIBING THE SUN'S POSITION. THE ROUTINE RETURNS ITS OUTPUT TO
!     THE LONG TERM STORAGE: TENDENCIES OF T AND SURFACE SOLAR FLUX.

!     METHOD.
!     -------

!          A CALL TO SUBROUTINE *SOLANG* GIVES FIELDS OF SOLAR ZENITH
!     ANGLES AND RELATIVE DAY LENGTH FROM WHICH AN EFFECTIVE SOLAR
!     INFLUX IS COMPUTED. THE RESULTS ARE OF COURSE DIFFERENT DEPENDING
!     ON THE SWITCH ON OR OFF OF THE DIURNAL CYCLE. PRODUCT OF SOLAR
!     INFLUX BY TRANSMISSIVITIES LEADS TO SOLAR FLUXES. THEN THE
!     TEMPERATURES ARE INTERPOLATED/EXTRAPOLATED TO THE LAYER BOUNDARIES
!     (AT THE BOTTOM ONE TAKES THE SURFACE TEMPERATURE) AND A PRODUCT BY
!     EMISSIVITIES OF SIGMA*T**4 GIVES THERMAL FLUXES. THE TWO FLUXES
!     ARE ADDED AND DIVERGENCES COMPUTED TO GIVE HEATING RATES.

!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!          SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION FOR DETAILS
!     ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     AUTHOR.
!     -------
!     J.-F. GELEYN     E.C.M.W.F.    82/06/03.

!     MODIFICATIONS.
!     --------------
!     J.-J. MORCRETTE  E.C.M.W.F.    90/01/17.      ADAPTATION TO I.F.S.
!     J.-J. MORCRETTE  E.C.M.W.F. 95/04/18.   output downward surf. flux
!-----------------------------------------------------------------------

      USE YOMPHY3  , ONLY : RII0
      USE YOMCST   , ONLY : RG       ,RSIGMA   ,R        ,RCPD
      USE YOETHF   , ONLY : RVTMP2
      USE YOERDI   , ONLY : RRAE

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL
     &     PALB(KLON) 
     &  ,  PAPHM1(KLON,KLEV+1) , PAPM1(KLON,KLEV)
     &  ,  PCLC(KLON,KLEV)     , PDP(KLON,KLEV)      
     &  ,  PEMIS(KLON)
     &  ,  PEMTED (KLON,KLEV+1), PEMTEU (KLON,KLEV+1)
     &  ,  PMU0(KLON)
     &  ,  PTRSOL (KLON,KLEV+1), PTRSOD(KLON)
     &  ,  PQIWP(KLON,KLEV)    , PQLWP(KLON,KLEV)
     &  ,  PQM1(KLON,KLEV)
     &  ,  PTE(KLON,KLEV)
     &  ,  PTM1(KLON,KLEV)     , PTSM1M(KLON)
     &  ,  PHRSW(KLON,KLEV)    , PHRLW(KLON,KLEV)

     &  ,  PFRSO(KLON,KLEV+1)  , PFRTH(KLON,KLEV+1)
     &  ,  PFRSOD(KLON)        , PFRTHD(KLON)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL
     &     ZDTDT(KLON)             , ZDT   (KLON,KLEV)
     &  ,  ZFLW   (KLON,KLEV+1)    , ZFLW0  (KLON,KLEV+1)
     &  ,  ZFLB(KLON) , ZFLT(KLON) , ZFSO(KLON) , ZFTE(KLON)
     &  ,  ZFSWT(KLON), ZFSWB(KLON), ZFLWT(KLON), ZFLWB(KLON)
     &  ,  ZFRTHU(KLON),ZI0(KLON)  , ZMU0(KLON)
     &  ,  ZTENDH(KLON)
!     R  ,  ZTH(KLON,KLEV+1)
     &  ,  ZTH4(KLON)

!     ------------------------------------------------------------------

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

      ZTMST=PTSPHY
      ZCONS1=RRAE*(RRAE+2.)
      ZCONS3=RG/RCPD
      ILONS=KFDIA-KIDIA+1
      ZBUD = 1.
      ZRII0=RII0

!     ------------------------------------------------------------------

!*         1.     SECURITIES.
!                 -----------



!     ------------------------------------------------------------------

!*         2.     INCIDENT SOLAR RADIATION
!                 ------------------------


      DO JL=KIDIA,KFDIA
        IF (PMU0(JL).GE.1.E-10) THEN
          ZI0(JL)=RRAE/(SQRT(PMU0(JL)**2+ZCONS1)-PMU0(JL)) * ZRII0
        ELSE
          ZI0(JL)=0.
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!*         3.     TEMPERATURES AT LAYERS' BOUNDARIES.
!                 -----------------------------------


!      DO 312 JK=2,KLEV
!      DO 311 JL=KIDIA,KFDIA
!      ZTH(JL,JK)=(PTM1(JL,JK-1)*PAPM1(JL,JK-1)
!     S        *(PAPM1(JL,JK)-PAPHM1(JL,JK))
!     S        +PTM1(JL,JK)*PAPM1(JL,JK)*(PAPHM1(JL,JK)-PAPM1(JL,JK-1)))
!     S        *(1./(PAPHM1(JL,JK)*(PAPM1(JL,JK)-PAPM1(JL,JK-1))))
! 311  CONTINUE
! 312  CONTINUE

!      DO 313 JL=KIDIA,KFDIA
!      ZTH(JL,KLEV+1)=PTSM1M(JL)
!      ZTH(JL,1)=PTM1(JL,1)-PAPM1(JL,1)*(PTM1(JL,1)-ZTH(JL,2))
!     S          /(PAPM1(JL,1)-PAPHM1(JL,2))
! 313  CONTINUE


!     ------------------------------------------------------------------

!*         4.     FLUXES AND THEIR DIVERGENCES.
!                 ------ --- ----- ------------


!*         4.1     TOP FLUX.


      DO JL=KIDIA,KFDIA
        ZFSO(JL)=ZI0(JL)*PTRSOL(JL,1)
!      ZFTE(JL)=RSIGMA*ZTH(JL,1)**4*PEMTED(JL,1)
        ZFTE(JL)=PEMTED(JL,1)
        ZFSWT(JL)=ZFSO(JL)
        ZFLWT(JL)=ZFTE(JL)
        ZFLT(JL)=ZFSO(JL)+ZFTE(JL)
        PFRTH(JL,1)=ZFTE(JL)
        PFRSO(JL,1)=ZFSO(JL)
      ENDDO


!*         4.2     VERTICAL LOOP, BOTTOM FLUX AND HEATING RATE.

!***
      DO JK=1,KLEV
!***
        DO JL=KIDIA,KFDIA
          ZFSO(JL)=ZI0(JL)*PTRSOL(JL,JK+1)
!      ZFTE(JL)=RSIGMA*ZTH(JL,JK+1)**4*PEMTED(JL,JK+1)
          ZFTE(JL)=PEMTED(JL,JK+1)
          ZFSWB(JL)=ZFSO(JL)
          ZFLWB(JL)=ZFTE(JL)
          ZFLB(JL)=ZFSO(JL)+ZFTE(JL)
          IF(.NOT.LDZERO) THEN
            ZDTDT(JL)=-ZCONS3*(ZFLB(JL)-ZFLT(JL))/((PAPHM1(JL,JK+1)
     &       -PAPHM1(JL,JK))*(1.+RVTMP2*PQM1(JL,JK)))
            PTE(JL,JK)=PTE(JL,JK)+ZDTDT(JL)
          ENDIF   
          PHRSW(JL,JK)=-ZCONS3*(ZFSWB(JL)-ZFSWT(JL))/((PAPHM1(JL,JK+1)
     &     -PAPHM1(JL,JK))*(1.+RVTMP2*PQM1(JL,JK)))
          PHRLW(JL,JK)=-ZCONS3*(ZFLWB(JL)-ZFLWT(JL))/((PAPHM1(JL,JK+1)
     &     -PAPHM1(JL,JK))*(1.+RVTMP2*PQM1(JL,JK)))
        ENDDO

!*         4.4     FLUX SWAP, END OF THE LOOP AND SURFACE SOLAR FLUX.

        DO JL=KIDIA,KFDIA
          ZFLT(JL)=ZFLB(JL)
          ZFSWT(JL)=ZFSWB(JL)
          ZFLWT(JL)=ZFLWB(JL)
          PFRTH(JL,JK+1)=ZFTE(JL)
          PFRSO(JL,JK+1)=ZFSO(JL)
        ENDDO
!***
      ENDDO
!***


!*         4.5     SOLAR AND TERRESTRIAL DOWNWARD FLUXES AT SURFACE


      DO JL=KIDIA,KFDIA
        PFRSOD(JL)=ZI0(JL)*PTRSOD(JL)
!      ZTH4(JL)=RSIGMA*ZTH(JL,KLEV+1)**4
!      ZFRTHU(JL)=ZTH4(JL)*(1.+PEMTED(JL,KLEV+1)
!     *                  *(1.-PEMIS(JL))/PEMIS(JL))
!      PFRTHD(JL)=ZFRTHU(JL)+ZTH4(JL)*PEMTED(JL,KLEV+1)
        ZTH4(JL)=RSIGMA*PTSM1M(JL)**4
        PFRTHD(JL)=(PEMTED(JL,KLEV+1)+PEMIS(JL)*ZTH4(JL))/PEMIS(JL)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADHEATN
